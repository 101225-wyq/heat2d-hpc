"""Check shared-clock traces and find consecutive, directed stalls without double counting."""
import argparse
from collections import defaultdict, namedtuple
import csv
import gzip
from pathlib import Path
from statistics import median

from mixed_hybrid_report import expect, read, worker_totals, write
from mixed_pin_report import paired
from mixed_progress_report import timing
from mixed_tail_report import phases
from mixed_wave_run import BARRIER, WIDE, CPUS, EVENTS, JOBS, MODES, PLAIN, TRIALS, WORKERS, design, plain_plan

Event = namedtuple("Event", EVENTS[5:])
LIMIT = 1000  # nanoseconds
TOTALS = ("span_us compute_us r0_primary_us r3_peer_us post_us test_us recv_us "
          "send_us sync_us late_us late_hits two three").split()
KEY = "job slot mode".split()
WINDOW = KEY + ["group", "first", "last"] + TOTALS
SOLVE = KEY + "group timed_tail advance_ms profile_ms involuntary".split() + TOTALS
LINK = "mode group source target one two three late_us".split()
GROUP = ("mode group solves jobs coincident preempted trace_median_ms late_share_pct".split()
         + TOTALS)
SUMMARY = ("mode jobs solves median_ms p90_ms trace_median_ms trace_pct job_wins "
           "median_pct median_low median_high p90_pct p90_low p90_high max_error").split()
PULSE = "job source step send_marker_us first_us second_us third_us hops".split()


def neighbors(rank):
    return [n for n in (rank-1, rank+1) if 0 <= n < 4]


def read_steps(reader, r):
    """Step-major indexing. All timestamps are relative to ONE origin per solve."""
    steps = []
    for step in range(1, 97):
        current = []
        for rank in range(4):
            row = next(reader, [])
            if len(row) != len(EVENTS) or row[:5] != [str(r["job"]), str(r["slot"]), r["mode"],
                                                      str(rank), str(step)]:
                raise ValueError("missing or reordered timestamp")
            e = Event(*map(int, row[5:]))
            if (min(e) < 0 or tuple(sorted(e[:8])) != e[:8] or e.test_ns > e.ready_ns-e.posted_ns
                    or not e.peer_begin_ns <= e.peer_arrive_ns <= e.peer_leave_ns
                    or max(e.arrive_ns, e.peer_arrive_ns) > min(e.leave_ns, e.peer_leave_ns)
                    or max(e.leave_ns, e.peer_leave_ns) > 1e9*r["profile_s"]+1000):
                raise ValueError("invalid step phases or barrier")
            if steps:
                prev = steps[-1][rank]
                if prev.leave_ns > e.begin_ns or prev.peer_leave_ns > e.peer_begin_ns:
                    raise ValueError("overlapping time levels")
            current.append(e)
        for rank, e in enumerate(current):
            if any(current[n].begin_ns > e.received_ns for n in neighbors(rank)):
                raise ValueError("receive finished before neighbor entered the step")
        steps.append(current)
    if min(min(e.begin_ns, e.peer_begin_ns) for e in steps[0]) != 0:
        raise ValueError("wrong shared clock origin")
    return steps


def check_gate(info,max_attempts=30):
    if not (1 <= info["attempt"] <= max_attempts and info["mean_busy"] <= .05 and
            info["mean_busy"] <= info["peak_busy"]+1e-12 and info["peak_busy"] <= .25):
        raise ValueError("invalid load gate")


def load(source, repeat=False, control=False, barrier=False):
    jobs = read(source/"jobs.csv", JOBS)
    trials = read(source/"records.csv", TRIALS)
    workers = read(source/"workers.csv", WORKERS)
    plan = list(design(repeat, control, barrier))
    count = sum(len(seq) for _, _, seq in plan)
    if (len(jobs), len(trials), len(workers)) != (len(plan), count, count*8):
        raise ValueError("incomplete experiment")
    with gzip.open(source/"steps.csv.gz", "rt", newline="") as file:
        reader = csv.reader(file, strict=True)
        if next(reader, []) != EVENTS:
            raise ValueError("bad timeline header")
        i = 0
        for job, first, modes in plan:
            info = jobs[job-1]
            expect(info, job=job, profile_first=first)
            check_gate(info)
            elapsed = 0
            for slot, mode in enumerate(modes, 1):
                r = trials[i]
                expect(r, job=job, slot=slot, mode=mode, profile_first=first)
                if (not 0 < r["advance_s"] <= r["total_s"] or r["profile_s"] <= 0 or
                        max(r[k] for k in TRIALS[-4:]) > 1e-12):
                    raise ValueError("invalid time or field mismatch")
                elapsed += r["total_s"] + r["profile_s"]
                w = workers[8*i:8*i+8]
                i += 1
                for t in w:
                    expect(t, job=job, slot=slot, mode=mode)
                    t.update(block=job, ranks=4, N=256, layout="DRNR")
                    if abs(t["exchange_s"]-t["post_s"]-t["test_s"]-t["wait_s"]) > 1e-12:
                        raise ValueError("MPI phases disagree")
                worker_totals(w, job, 4, 256, "DRNR", CPUS, r["profile_s"])
                measured = dict(r, mode="direct", steps=96)
                phases(measured, w)
                r.update(involuntary=measured["involuntary"], pair=job)
                r["events"] = read_steps(reader, r)
                for rank in range(4):
                    poll = sum(step[rank].test_ns for step in r["events"])
                    if abs(poll-1e9*w[2*rank]["test_s"]) > 96:
                        raise ValueError("polling time mismatch")
            if elapsed > info["job_s"]+1e-6:
                raise ValueError("impossible job duration")
        if next(reader, None) is not None:
            raise ValueError("extra steps")
    return trials


def links(steps, limit=LIMIT):
    """Charge only the latest neighbor. A chain must still be waiting at the
    ORIGINAL sender's begin stamp, not merely see another wait one step later."""
    for s, current in enumerate(steps):
        for dst, e in enumerate(current):
            src = max(neighbors(dst), key=lambda n: current[n].begin_ns)
            start = current[src].begin_ns
            late = start-e.ready_ns
            if late < limit:
                continue
            gaps = [late]
            direction = dst-src
            for lag in (1, 2):
                target = dst+direction*lag
                if not (0 <= target < 4 and s+lag < len(steps)):
                    break
                gap = start-steps[s+lag][target].ready_ns
                if gap < limit:
                    break
                gaps.append(gap)
            yield s, src, dst, gaps


def window(steps, stalls, lo, hi):
    part = steps[lo:hi]
    entries = [e for step in part for e in step]
    local = [g for s, _, _, g in stalls if lo <= s < hi]

    def work(e):
        return e.ready_ns-e.posted_ns-e.test_ns + e.edges_ns-e.received_ns

    def peer(e):
        return e.peer_arrive_ns-e.peer_begin_ns

    # Differences between successive maximum barrier exits telescope exactly.
    def end(step):
        return max(max(e.leave_ns, e.peer_leave_ns) for e in step)

    return [(end(part[-1])-(end(steps[lo-1]) if lo else 0))/1000,
            sum(work(e)+peer(e) for e in entries)/8000,
            sum(work(step[0]) for step in part)/1000, sum(peer(step[3]) for step in part)/1000,
            sum(e.posted_ns-e.begin_ns for e in entries)/4000, sum(e.test_ns for e in entries)/4000,
            sum(e.received_ns-e.ready_ns for e in entries)/4000,
            sum(e.sent_ns-e.edges_ns for e in entries)/4000,
            sum(e.leave_ns-e.arrive_ns+e.peer_leave_ns-e.peer_arrive_ns for e in entries)/8000,
            sum(g[0] for g in local)/4000, len(local),
            sum(len(g)>=2 for g in local), sum(len(g)==3 for g in local)]

PLAIN_SUMMARY = ("mode jobs solves median_ms p90_ms job_wins median_pct median_low median_high "
                 "p90_pct p90_low p90_high max_error").split()


def untraced(source, output, barrier=False, wide=False):
    modes_to_compare = WIDE if wide else BARRIER if barrier else MODES
    jobs, rows = read(source/"jobs.csv", JOBS), read(source/"records.csv", PLAIN)
    if (len(jobs), len(rows)) != (64, 512):
        raise ValueError("missing plain trial")
    for job, modes in plain_plan(barrier, wide):
        info = jobs[job-1]
        expect(info, job=job, profile_first=0)
        check_gate(info)
        elapsed = 0
        for i, m in enumerate(modes):
            r = rows[8*(job-1)+i]
            expect(r, job=job, slot=i+1, mode=m)
            if (not 0 < r["advance_s"] <= r["total_s"] or
                    max(r[k] for k in PLAIN[-2:]) > 1e-12):
                raise ValueError("bad plain trial")
            elapsed += r["total_s"]
            r["pair"] = job
        if elapsed > info["job_s"]+1e-6:
            raise ValueError("impossible plain job duration")
    groups = [[r for r in rows if r["mode"]==m] for m in modes_to_compare]
    result = []
    for m, g in zip(modes_to_compare, groups):
        wins, effects = paired(g, groups[0])
        result.append([m, len(jobs), len(g), *timing(g), wins,
                       *(x for v in effects for x in (v[1], v[4], v[5])),
                       max(r[k] for r in g for k in PLAIN[-2:])])
    output.mkdir(parents=True, exist_ok=True)
    write(output/"summary.csv", PLAIN_SUMMARY, result)


def overlap(r, s, src, dst):
    # Portions of the late interval during which the sender was blocked
    # in the previous step. The two intervals are disjoint for one worker.
    if s == 0:
        return 0, 0
    prev = r["events"][s-1][src]
    a = r["events"][s][dst].ready_ns
    return (max(0, prev.received_ns-max(a, prev.ready_ns)),
            max(0, prev.peer_arrive_ns-max(a, prev.arrive_ns)))


def sensitivity(g):
    for limit in (500, 1000, 2000, 5000):
        calls = two = three = late = recv = peer = 0
        for r in g:
            stalls = r["stalls"] if limit == LIMIT else links(r["events"], limit)
            for s, src, dst, gaps in stalls:
                calls += 1
                two += len(gaps)>=2
                three += len(gaps)==3
                late += gaps[0]
                wait, sync = overlap(r, s, src, dst)
                recv += wait
                peer += sync
        yield [limit, calls, two, three, late/1000, recv/1000, peer/1000]


def analyze(rows, out, example=False, modes=MODES):
    out.mkdir(parents=True, exist_ok=True)
    summaries, groups, edges, windows, solves = [], [], [], [], []
    thresholds = []
    baseline = [r for r in rows if r["mode"] == modes[0]]
    for mode in modes:
        subset = [r for r in rows if r["mode"] == mode]
        size = (len(subset)+9)//10
        med, p90 = timing(subset)
        trace = 1000*median(r["profile_s"] for r in subset)
        wins, effects = paired(subset, baseline)
        summaries.append([mode, len({r["job"] for r in subset}), len(subset), med, p90,
                          trace, 100*(trace/med-1), wins,
                          *(x for v in effects for x in (v[1], v[4], v[5])),
                          max(r[k] for r in subset for k in TRIALS[-4:])])
        ordered = sorted(subset, key=lambda r: r["profile_s"])
        timed = sorted(subset, key=lambda r: r["advance_s"])
        for r in subset:
            r.update(group="middle", timed_tail=0)
        for r in timed[-size:]:
            r["timed_tail"] = 1
        for r in ordered[:len(ordered)//2]:
            r["group"] = "fast"
        for r in ordered[-size:]:
            r["group"] = "tail"
        for r in subset:
            key = [r[k] for k in KEY] + [r["group"]]
            events = r["events"]
            stalls = r["stalls"] = list(links(events))
            for start in range(0, 96, 8):
                windows.append([*key, start+1, start+8, *window(events, stalls, start, start+8)])
            totals = window(events, stalls, 0, 96)
            r.update(zip(TOTALS, totals, strict=True))
            solves.append([*key, r["timed_tail"], 1000*r["advance_s"], 1000*r["profile_s"],
                           r["involuntary"], *totals])

        for name in ("all", "fast", "tail"):
            g = [r for r in subset if name=="all" or r["group"]==name]
            thresholds.extend([mode, name, *v] for v in sensitivity(g))
            denom = sum(r["recv_us"] for r in g)
            groups.append([mode, name, len(g), len({r["job"] for r in g}),
                           sum(r["timed_tail"] for r in g), sum(r["involuntary"]>0 for r in g),
                           1000*median(r["profile_s"] for r in g),
                           100*sum(r["late_us"] for r in g)/denom,
                           *(median(r[k] for r in g) for k in TOTALS)])
            gaps = defaultdict(list)
            for r in g:
                for _, src, dst, delays in r["stalls"]:
                    gaps[src, dst].append(delays)
            for src in range(4):
                for dst in neighbors(src):
                    values = gaps[src, dst]
                    edges.append([mode, name, src, dst, len(values), sum(len(v)>=2 for v in values),
                                  sum(len(v)==3 for v in values), sum(v[0] for v in values)/1000])
    for name, header, data in (("summary", SUMMARY, summaries), ("groups", GROUP, groups),
                               ("links", LINK, edges), ("windows", WINDOW, windows),
                               ("solves", SOLVE, solves)):
        write(out/(name+".csv"), header, data)
    write(out/"sensitivity.csv", ("mode group min_ns one two three late_us "
                                 "previous_recv_us previous_peer_us").split(), thresholds)
    if example:
        # Illustrate a real chain, preferably in a slow solve. Do not inject
        # or splice samples. Include the source's preceding step for context.
        candidates = [(r, s, gaps) for r in baseline for s, _, _, gaps in r["stalls"]
                      if 1 <= s <= 93 and len(gaps)>=2]
        if not candidates:
            return None
        best = max((len(g), r["group"]=="tail") for r, s, g in candidates)
        chosen = [(r, s, g) for r, s, g in candidates if (len(g), r["group"]=="tail")==best]
        middle = median(g[0] for _, _, g in chosen)
        r, s, _ = min(chosen, key=lambda item: abs(item[2][0]-middle))
        return [[r[k] for k in KEY] + [rank, j+1, *r["events"][j][rank]]
                for j in range(s-1, s+3) for rank in range(4)]


def pulses(rows):
    for r in rows:
        events = r["events"]
        for s, src, direction in ((24, 0, 1), (64, 3, -1)):
            injected = events[s-1][src]
            delays = [events[s][src].begin_ns-events[s+i][src+(i+1)*direction].ready_ns
                      for i in range(3)]
            hops = next((len(g) for step, a, b, g in links(events) if step==s and a==src), 0)
            yield [r["job"], src, s, (injected.sent_ns-injected.edges_ns)/1000,
                   *(x/1000 for x in delays), hops]


def report(source, output):
    untraced(source/"plain", output/"plain")
    control = load(source/"control", control=True)
    (output/"control").mkdir(parents=True, exist_ok=True)
    write(output/"control"/"pulses.csv", PULSE, pulses(control))
    for phase in ("first", "repeat"):
        example = analyze(load(source/phase, repeat=phase=="repeat"), output/phase, phase=="repeat")
        if phase == "repeat" and example:
            write(output/"example.csv", EVENTS, example)
        elif phase == "repeat":
            print("No multi-hop example found. Do not plot a previous example.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report(args.source, args.output)
