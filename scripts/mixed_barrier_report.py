"""Time ordering at the first three-hop dependency. All internal intervals are ns."""
import argparse
from collections import Counter
from pathlib import Path
from statistics import median, quantiles

from mixed_hybrid_report import write
import mixed_wave_report as wave
from mixed_wave_run import BARRIER, EVENTS

LIMIT = 10_000
KINDS = ("initial", "exit", "worker", "primary", "other")
ID = "job slot mode step rank kind".split()
DELTA = ("arrival_ns common_ns exit_ns transition_ns inherited_ns restart_ns "
         "elapsed_ns worker_ns primary_ns recv_ns send_ns back_wait_ns").split()
START = ID + ["reason", "group", "first_ns", "second_ns", "third_ns"] + DELTA
METRICS = "arrival common exit".split()


def barrier(e):
    """Signed gaps: positive means worker later. Common time ends at first exit."""
    arrival = e.peer_arrive_ns-e.arrive_ns
    common = min(e.leave_ns, e.peer_leave_ns)-max(e.arrive_ns, e.peer_arrive_ns)
    exit_gap = e.peer_leave_ns-e.leave_ns
    if common < 0:
        raise ValueError("exit before last arrival")
    return arrival, common, exit_gap


def diagnose(events, s, rank, threshold=LIMIT):
    """One label for a preceding interval, not a causal or scheduler verdict.

    s indexes the delayed post (zero-based). Only the primary can make
    the post. A late worker *exit* on s-1 cannot gate that post directly.
    The preceding exit skew on s-2 can, via late arrival on s-1.
    """
    if s < 2:
        return "initial", "insufficient_history", [""]*len(DELTA)
    e = events[s-1][rank]
    arrival, common, leave = barrier(e)
    transition = events[s][rank].begin_ns-e.leave_ns
    inherited = barrier(events[s-2][rank])[2]
    restart = e.peer_begin_ns-e.begin_ns-inherited
    worker = e.peer_arrive_ns-e.peer_begin_ns
    primary = e.arrive_ns-e.begin_ns
    elapsed = worker-primary
    if inherited+restart+elapsed != arrival or transition < 0:
        raise ValueError("inconsistent start and arrival")
    # Intersect the primary's extra interval with its wait for a neighbor
    # that had not started. This can be feedback from an earlier halo delay.
    neighbor = events[s-1][1 if rank == 0 else 2]
    back = max(0, min(neighbor.begin_ns, e.received_ns)-max(e.peer_arrive_ns, e.ready_ns))
    values = [arrival, common, leave, transition, inherited, restart, elapsed,
              worker, primary, e.received_ns-e.ready_ns, e.sent_ns-e.edges_ns, back]
    sizes = [abs(arrival), common, max(0, -leave), transition]
    if max(sizes) < threshold:
        return "other", "small", values
    index = sizes.index(max(sizes))
    if index > 0:
        kind, reason = (("other", "common"), ("exit", "primary_exit"),
                        ("other", "transition"))[index-1]
        return kind, reason, values
    sign = 1 if arrival > 0 else -1
    components = [sign*x for x in (inherited, restart, elapsed)]
    index = components.index(max(components))
    if index == 0:
        return "exit", "inherited_worker" if sign == 1 else "inherited_primary", values
    if index == 1:
        return "other", "restart", values
    return ("worker" if sign == 1 else "primary"), "elapsed", values


def first_link(r, limit):
    # Same-time opposite three-hop origins cannot both be waiting for
    # each other, but keep a deterministic order in case of ties.
    stalls = r["stalls"] if limit == wave.LIMIT else wave.links(r["events"], limit)
    return next(((s, src, gaps) for s, src, _, gaps in stalls if len(gaps) == 3), None)


def start_row(r, link, threshold=LIMIT):
    s, rank, gaps = link
    kind, reason, values = diagnose(r["events"], s, rank, threshold)
    return [r[k] for k in wave.KEY]+[s+1, rank, kind, reason, r["group"], *gaps, *values]


def controls(rows):
    for r in rows:
        events = r["events"]
        hops = {(s, src): len(g) for s, src, _, g in wave.links(events)}
        for rank, index, label, post in [(0, 23, "arrival", 24), (3, 63, "exit", 65)]:
            e = events[index][rank]
            a, common, x = barrier(e)
            marker = e.peer_arrive_ns-e.peer_begin_ns if rank == 0 else e.peer_leave_ns-e.peer_arrive_ns
            if marker < 150_000:
                raise ValueError("missing 150 us control pulse")
            kind, reason, _ = diagnose(events, post, rank)
            yield [r[k] for k in wave.KEY]+[rank, index+1, label, marker, a, common, x,
                                           post+1, kind, reason, hops.get((post, rank), 0)]


def distribution(g):
    # The two waiting intervals sum to abs(arrival) + 2*common + abs(exit).
    values = [barrier(e) for r in g for step in r["events"] for e in step]
    for name, data in zip(METRICS, zip(*values)):
        us = [abs(v)/1000 for v in data]
        q = quantiles(us, n=100, method="inclusive")
        yield [name, len(us), median(us), q[89], q[98], max(us),
               sum(v >= LIMIT for v in data), sum(v <= -LIMIT for v in data),
               sum(us)/len(g)/8*(2 if name=="common" else 1)]


PHASES = "post independent poll receive edges send last worker".split()


def phases(e):
    parts = (e.posted_ns-e.begin_ns, e.ready_ns-e.posted_ns-e.test_ns, e.test_ns,
             e.received_ns-e.ready_ns, e.edges_ns-e.received_ns, e.sent_ns-e.edges_ns,
             e.arrive_ns-e.sent_ns, e.peer_arrive_ns-e.peer_begin_ns)
    if min(parts) < 0 or sum(parts[:-1]) != e.arrive_ns-e.begin_ns:
        raise ValueError("invalid phase partition")
    return parts


def compare_phases(rows, starts):
    # Match on implementation, sending rank and exact step. Use all other
    # solves in this campaign, including slow ones. No traced/ordinary mixing.
    for job, slot, mode, step, rank, kind, *_ in starts:
        if step < 3:
            continue
        sample, controls = None, []
        for r in rows:
            if r["mode"] != mode:
                continue
            values = phases(r["events"][step-2][rank])
            if (r["job"], r["slot"]) == (job, slot):
                sample = values
            else:
                controls.append(values)
        typical = [median(v) for v in zip(*controls)]
        diff = [v-m for v, m in zip(sample, typical, strict=True)]
        main = max(range(len(PHASES)-1), key=lambda i: diff[i])
        yield [job, slot, mode, step, rank, kind, len(controls), PHASES[main],
               *sample, *typical, *diff]


def breakdown(rows, out):
    starts, metrics, sensitivity, risks = [], [], [], []
    for mode in BARRIER:
        subset = [r for r in rows if r["mode"] == mode]
        for group in ("all", "fast", "tail"):
            g = [r for r in subset if group == "all" or r["group"] == group]
            metrics.extend([mode, group, *v] for v in distribution(g))
        hits, base = Counter(), Counter()
        for r in subset:
            link = first_link(r, wave.LIMIT)
            if link:
                starts.append(start_row(r, link))
            # Keep both endpoints until the first three-hop chain inclusive.
            # Exclude the first two steps (no history) and final two steps.
            stop = 94 if link is None else link[0]+1
            for s in range(2, stop):
                for rank in (0, 3):
                    kind, _, _ = diagnose(r["events"], s, rank)
                    base[kind] += 1
                    if link and (s, rank) == link[:2]:
                        hits[kind] += 1
        for kind in KINDS[1:]:
            risks.append([mode, kind, base[kind], hits[kind]])
        for limit in (1000, 5000):
            links = [(r, first_link(r, limit)) for r in subset]
            for cut in (5000, LIMIT, 20000):
                counts = Counter(start_row(r, link, cut)[5] for r, link in links if link)
                sensitivity.append([mode, limit, cut, len(subset), sum(counts.values()),
                                    *(counts[k] for k in KINDS)])
    write(out/"starts.csv", START, starts)
    columns = [name+"_"+suffix for suffix in ("ns", "median_ns", "extra_ns") for name in PHASES]
    write(out/"phases.csv", ID+["references", "primary_peak"]+columns, compare_phases(rows, starts))
    write(out/"barriers.csv", ("mode group metric observations median_us p90_us p99_us max_us "
                               "positive_ge10 negative_ge10 avg_wait_us_per_thread").split(), metrics)
    write(out/"cutoffs.csv", "mode link_ns gap_ns solves starts".split()+list(KINDS), sensitivity)
    write(out/"opportunities.csv", "mode kind opportunities firsts".split(), risks)
    return starts


def report(source, output):
    wave.untraced(source/"plain", output/"plain", barrier=True)
    probes = wave.load(source/"control", control=True, barrier=True)
    (output/"control").mkdir(parents=True, exist_ok=True)
    write(output/"control"/"checks.csv",
          ("job slot mode rank step pulse marker_ns arrival_ns common_ns exit_ns "
           "post_step kind reason hops").split(), controls(probes))
    candidates = []
    for phase in ("first", "repeat"):
        rows = wave.load(source/phase, repeat=phase=="repeat", barrier=True)
        wave.analyze(rows, output/phase, modes=BARRIER)
        starts = breakdown(rows, output/phase)
        by_key = {(r["job"], r["slot"]): r for r in rows}
        for start in starts:
            job, slot, mode, step, rank, kind = start[:6]
            if mode=="direct" and step >= 3:
                r = by_key[job, slot]
                candidates.append((r["group"] == "tail", phase, start, r))
    if not candidates:
        print("No three-hop example with sufficient history. Skip plotting.")
        return
    # First chain only. Prefer the most frequent kind among the slow solves,
    # then the event closest to the median first-hop lead in that group.
    pool = [v for v in candidates if v[0]] or candidates
    top = Counter(v[2][5] for v in pool).most_common(1)[0][0]
    pool = [v for v in pool if v[2][5] == top]
    mid = median(v[2][8] for v in pool)
    _, phase, start, r = min(pool, key=lambda v: abs(v[2][8]-mid))
    s = start[3]-1
    write(output/"example_info.csv", ["phase"]+ID, [[phase]+start[:6]])
    write(output/"example.csv", EVENTS,
          (start[:3]+[rank, i+1, *r["events"][i][rank]]
           for i in range(s-2, s+3) for rank in range(4)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report(args.source, args.output)
