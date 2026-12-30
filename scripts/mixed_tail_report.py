"""Validate worker traces and isolate slow diagnostic solves from ordinary timing."""
import argparse
from pathlib import Path
from statistics import mean, median

from mixed_hybrid_report import write
from mixed_light_report import COMPARE, compare, metrics
from mixed_overlap_report import load_campaign
from mixed_tail_run import BLOCKS, LAYOUTS, MODES, WORKERS, plan

SPLIT = ("staged", "direct", "shift")
PHASES = ("recv_ms send_ms wait_ms halo_ms step_ms sync_ms primary_sync_ms peer_sync_ms "
          "compute_max_ms compute_min_ms cpu_gap_ms post_ms test_ms").split()
SUMMARY = ("N layout mode ranks threads steps blocks median_ms p90_ms mpi_ms total_ms".split()
           + PHASES + "test_calls profile_ratio max_current max_previous".split())
GROUPS = ("N layout mode group samples profile_ms mpi_ms".split() + PHASES +
          "preempted voluntary context_switches coincident_tail".split())


def phases(r, group):
    mode = r["mode"]
    steps = r["steps"]
    main, peer = group[::2], group[1::2]
    for w in group:
        rank, t = w["rank"], w["thread"]
        separate = mode in SPLIT
        single = mode in ("direct", "shift")
        left, right = int(rank > 0), int(rank < 3)
        moved = 4 if mode == "shift" else 0
        independent = 32-right+moved if t else 32+(rank == 0)-left-moved
        edges = (0 if t else left+right) if single else (right if t else left)
        if (independent, edges) != (w["independent_rows"], w["edge_rows"]):
            raise ValueError("unexpected work partition")
        if bool(w["halo_wait_s"]) == single or w["step_wait_s"] <= 0:
            raise ValueError("invalid barrier record")
        if (w["cpu_s"] <= 0 or not 0 < w["loop_s"] <= r["profile_s"]+1e-6 or
                sum(w[f] for f in ("compute_s", "exchange_s", "halo_wait_s",
                                    "step_wait_s")) > w["loop_s"]+1e-6):
            raise ValueError("inconsistent worker duration")
        if separate and not t:
            if (min(w["recv_wait_s"], w["send_wait_s"]) <= 0 or
                    abs(w["wait_s"]-w["recv_wait_s"]-w["send_wait_s"]) > 1e-12):
                raise ValueError("split MPI wait mismatch")
        elif w["recv_wait_s"] or w["send_wait_s"]:
            raise ValueError("unexpected split wait")
        calls, done, sweeps = w["test_calls"], w["test_done"], w["test_sweeps"]
        if t or mode == "blocking":
            if any((calls, done, sweeps, w["test_s"])):
                raise ValueError("unexpected poll")
        else:
            targets = (left+right)*(2 if mode == "poll" else 1)
            if not (w["test_s"] > 0 and steps <= sweeps <= steps*((independent-1)//16)
                    and done <= targets*steps
                    and targets*steps+sweeps-steps <= calls <= targets*sweeps):
                raise ValueError("invalid polling budget")

    def avg(workers, *keys):
        return 1000*mean(sum(w[k] for k in keys) for w in workers)

    sync = ("halo_wait_s", "step_wait_s")
    r.update(recv_ms=avg(main, "recv_wait_s"), send_ms=avg(main, "send_wait_s"),
             wait_ms=avg(main, "wait_s"), test_ms=avg(main, "test_s"),
             post_ms=avg(main, "post_s"), test_calls=sum(w["test_calls"] for w in main),
             halo_ms=avg(group, "halo_wait_s"), step_ms=avg(group, "step_wait_s"),
             sync_ms=avg(group, *sync), primary_sync_ms=avg(main, *sync),
             peer_sync_ms=avg(peer, *sync),
             compute_max_ms=1000*max(w["compute_s"] for w in group),
             compute_min_ms=1000*min(w["compute_s"] for w in group),
             cpu_gap_ms=1000*max(w["loop_s"]-w["cpu_s"] for w in group),
             involuntary=sum(w["involuntary"] for w in group),
             voluntary=sum(w["voluntary"] for w in group))


def load(source, repeat=False):
    return load_campaign(source, list(plan(repeat)), WORKERS, phases)


def report(source, output, repeat=False):
    samples = load(source, repeat)
    summary, groups, comparisons, traces = [], [], [], []
    for layout in LAYOUTS:
        cases = {m: [samples[256, layout, m, b] for b in range(1, BLOCKS+1)] for m in MODES}
        for mode, rows in cases.items():
            def mid(key):
                return median(r[key] for r in rows)

            ident = [256, layout, mode]
            summary.append([*ident, 4, 2, 96, len(rows), *metrics(rows), 1000*mid("total_s"),
                            *(mid(k) for k in PHASES), mid("test_calls"),
                            median(r["profile_s"]/r["advance_s"] for r in rows),
                            max(max(r["max_current"], r["profile_current"]) for r in rows),
                            max(max(r["max_previous"], r["profile_previous"]) for r in rows)])
            for base in ("recv", "poll", "blocking", "staged", "direct"):
                if mode != base:
                    comparisons.extend([*ident, base, *row] for row in compare(rows, cases[base]))
            # Do not attribute one solve's MPI waits to a different timed solve.
            timed = sorted(rows, key=lambda r: r["advance_s"])
            tagged = {r["block"] for r in timed[-8:]}
            ordered = sorted(rows, key=lambda r: r["profile_s"])
            buckets = (("lower_half", ordered[:36]), ("middle", ordered[36:64]),
                       ("upper_tail", ordered[-8:]))
            for name, subset in buckets:
                def central(key):
                    return median(r[key] for r in subset)

                groups.append([*ident, name, len(subset), 1000*central("profile_s"),
                               central("exchange_ms"), *(central(k) for k in PHASES),
                               sum(r["involuntary"] > 0 for r in subset),
                               sum(r["voluntary"] > 0 for r in subset),
                               sum(r["involuntary"]+r["voluntary"] for r in subset),
                               sum(r["block"] in tagged for r in subset)])
                for r in subset:
                    traces.append([*ident, r["block"], name, int(r["block"] in tagged),
                                   1000*r["advance_s"], 1000*r["profile_s"], r["exchange_ms"],
                                   *(r[k] for k in PHASES), r["involuntary"], r["voluntary"]])
    output.mkdir(parents=True, exist_ok=True)
    write(output/"summary.csv", SUMMARY, summary)
    write(output/"compare.csv", COMPARE, comparisons)
    write(output/"groups.csv", GROUPS, groups)
    header = ("N layout mode block group timed_tail advance_ms profile_ms mpi_ms".split()
              + PHASES + ["involuntary", "voluntary"])
    write(output/"traces.csv", header, traces)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeat", action="store_true")
    args = parser.parse_args()
    report(args.source, args.output, args.repeat)
