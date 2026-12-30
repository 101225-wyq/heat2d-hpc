"""Audit a balanced binding experiment. All diagnostics come from separate solves."""
import argparse
from collections import defaultdict
from pathlib import Path
from random import Random
from statistics import median, quantiles

from mixed_hybrid_report import write
from mixed_overlap_report import load_campaign
from mixed_pin_run import CPUS, WORKERS, design, focus_design, placements, schedule
from mixed_progress_report import timing
from mixed_tail_report import phases

SUMMARY = ("layout mask jobs samples median_ms p90_ms median_pct p90_pct score_pct "
           "job_wins total_ms mpi_ms recv_ms send_ms step_ms max_current max_previous").split()
CELLS = ("layout mask rank thread cpu rows tail_hits tail_samples tail_jobs row_tail_hits "
         "fast_hits fast_samples all_hits samples fast_us_row tail_us_row").split()
TRACES = ("layout mask job pair position slot group timed_tail advance_ms profile_ms "
          "rank thread cpu row_rank row_thread row_cpu recv_rank recv_ms send_ms "
          "step_ms mpi_ms compute_max_ms involuntary voluntary").split()
EFFECTS = ("layout mask metric change_pct omit_min_pct omit_max_pct "
           "bootstrap_low_pct bootstrap_high_pct").split()


def load(source, repeat=False, cpus=CPUS, focus=False):
    jobs = focus_design() if focus else design(repeat)

    def diagnose(r, group):
        phases(r, group)
        pair, pos, mask, _ = jobs[r["block"]]
        r.update(pair=pair, pos=pos, mask=mask, workers=group)
        for w in group:
            rows = w["independent_rows"] + w["edge_rows"]
            w["us_row"] = 1e6*w["compute_s"]/(rows*r["steps"])
        # A deterministic tie goes to the first worker in rank-major order.
        for field in ("compute_s", "us_row", "recv_wait_s"):
            r[field] = max(range(8), key=lambda i: group[i][field])

    return load_campaign(source, schedule(jobs), WORKERS, diagnose,
                         placements=placements(jobs, cpus), by_slot=True)


def changes(a, b):
    return [100*(x/y-1) for x, y in zip(timing(a), timing(b), strict=True)]


def paired(a, b):
    """Keep the jobs and all repeats of each paired block together."""
    def blocks(rows):
        grouped = defaultdict(list)
        for r in rows:
            grouped[r["pair"]].append(r)
        return grouped

    x, y = blocks(a), blocks(b)
    pairs = sorted(x)
    if x.keys() != y.keys() or any(len(x[i]) != len(y[i]) for i in pairs):
        raise ValueError("incomplete pairs")

    def sample(ids):
        return changes([r for i in ids for r in x[i]], [r for i in ids for r in y[i]])

    wins = sum(timing(x[i])[0] < timing(y[i])[0] for i in pairs)
    omitted = [sample(pairs[:j]+pairs[j+1:]) for j in range(len(pairs))]
    rng = Random(73)
    draws = [sample(rng.choices(pairs, k=len(pairs))) for _ in range(2000)]
    effects = []
    for i, (name, delta) in enumerate(zip(("median", "p90"), changes(a, b))):
        leave = [v[i] for v in omitted]
        q = quantiles([v[i] for v in draws], n=40, method="inclusive")
        effects.append([name, delta, min(leave), max(leave), q[0], q[-1]])
    return wins, effects


def diagnose_tails(rows, cells, traces):
    size = (len(rows)+9)//10
    timed = sorted(rows, key=lambda r: r["advance_s"])
    for r in timed:
        r["timed_tail"] = 0
    for r in timed[-size:]:
        r["timed_tail"] = 1
    ordered = sorted(rows, key=lambda r: r["profile_s"])
    fast, tail = ordered[:len(rows)//2], ordered[-size:]
    for r in ordered:
        r["group"] = "middle"
    for r in fast:
        r["group"] = "fast"
    for r in tail:
        r["group"] = "tail"

    for i, w in enumerate(rows[0]["workers"]):
        def hits(group, key="compute_s"):
            return sum(r[key] == i for r in group)

        def rate(group):
            return median(r["workers"][i]["us_row"] for r in group)

        cells.append([rows[0]["layout"], rows[0]["mask"], w["rank"], w["thread"], w["cpu"],
                      w["independent_rows"]+w["edge_rows"], hits(tail), len(tail),
                      len({r["block"] for r in tail if r["compute_s"] == i}), hits(tail, "us_row"),
                      hits(fast), len(fast), hits(rows), len(rows), rate(fast), rate(tail)])
    for r in rows:
        def identity(field):
            w = r["workers"][r[field]]
            return [w["rank"], w["thread"], w["cpu"]]

        traces.append([r["layout"], r["mask"], r["block"], r["pair"], r["pos"], r["slot"],
                       r["group"], r["timed_tail"], 1000*r["advance_s"], 1000*r["profile_s"],
                       *identity("compute_s"), *identity("us_row"), identity("recv_wait_s")[0],
                       r["recv_ms"], r["send_ms"], r["step_ms"], r["exchange_ms"],
                       r["compute_max_ms"], r["involuntary"], r["voluntary"]])


FACTORS = ("layout group factor value solves hits hit_jobs row_hits relative_us_row").split()


def factors(rows):
    """Each solve exposes all eight workers. Normalize for work and solve-wide speed."""
    out = []
    for label in ("DRNR", "RNDR"):
        for name in ("fast", "tail", "all"):
            selected = [r for r in rows if r["layout"] == label and
                        (name == "all" or r["group"] == name)]
            for field in ("cpu", "rank", "thread", "worker"):
                def key(w):
                    return 2*w["rank"]+w["thread"] if field == "worker" else w[field]

                rates, jobs = defaultdict(list), defaultdict(set)
                hits, scaled = defaultdict(int), defaultdict(int)
                for r in selected:
                    group = r["workers"]
                    base = median(w["us_row"] for w in group)
                    for w in group:
                        rates[key(w)].append(w["us_row"]/base)
                    winner = key(group[r["compute_s"]])
                    hits[winner] += 1
                    jobs[winner].add(r["block"])
                    scaled[key(group[r["us_row"]])] += 1
                for value in sorted(rates):
                    out.append([label, name, field, value, len(selected), hits[value],
                                len(jobs[value]), scaled[value], median(rates[value])])
    return out


def report(source, output, repeat=False, cpus=CPUS, focus=False):
    data = load(source, repeat, cpus, focus)
    summary, cells, traces, effects = [], [], [], []
    for label in ("DRNR", "RNDR"):
        groups = defaultdict(list)
        for r in data.values():
            if r["layout"] == label:
                groups[r["mask"]].append(r)
        for mask in sorted(groups):
            rows = groups[mask]
            diagnose_tails(rows, cells, traces)
            wins, tests = paired(rows, groups[0])
            effects.extend([label, mask, *v] for v in tests)
            med, p90 = (v[1] for v in tests)
            summary.append([label, mask, len({r["block"] for r in rows}), len(rows),
                            *timing(rows), med, p90, max(med, p90), wins,
                            1000*median(r["total_s"] for r in rows),
                            *(median(r[key] for r in rows)
                              for key in ("exchange_ms", "recv_ms", "send_ms", "step_ms")),
                            max(max(r["max_current"], r["profile_current"]) for r in rows),
                            max(max(r["max_previous"], r["profile_previous"]) for r in rows)])
    output.mkdir(parents=True, exist_ok=True)
    for name, columns, rows in (("summary", SUMMARY, summary), ("cells", CELLS, cells),
                                ("traces", TRACES, traces), ("effects", EFFECTS, effects),
                                ("factors", FACTORS, factors(data.values()))):
        write(output/(name+".csv"), columns, rows)
    if not repeat and not focus:
        # Lock a single non-baseline candidate using discovery DRNR timings only.
        candidates = [dict(zip(SUMMARY, row, strict=True)) for row in summary
                      if row[0] == "DRNR" and row[1] != 0]
        selected = min(candidates, key=lambda r: (r["score_pct"], r["mask"]))
        print("DRNR candidate", selected["mask"], "worst change (%)", selected["score_pct"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    phase = parser.add_mutually_exclusive_group()
    phase.add_argument("--repeat", action="store_true")
    phase.add_argument("--focus", action="store_true")
    parser.add_argument("--cpus", type=int, nargs=8, default=CPUS)
    args = parser.parse_args()
    report(args.source, args.output, args.repeat, args.cpus, args.focus)
