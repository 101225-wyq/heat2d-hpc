"""Audit all requests and reconstruct paired low-overhead progress comparisons."""
import argparse
from pathlib import Path
from statistics import median

from mixed_hybrid_report import write
from mixed_light_run import CASES, INTERVAL, MODES, WORKERS, key, plan
from mixed_overlap_report import load_campaign
from mixed_progress_report import timing

SUMMARY = ("N layout mode interval ranks threads steps blocks median_ms p90_ms mpi_ms total_ms "
           "post_ms test_ms wait_ms halo_ms step_ms calls sweeps eligible done_pct "
           "profile_ratio max_current max_previous").split()
BATCH = "batch N layout mode blocks median_ms p90_ms mpi_ms".split()
COMPARE = ("N layout mode base metric change_pct better_batches omit_min_pct omit_max_pct "
           "wins_paired paired_median_pct").split()


def counters(r, workers):
    steps = r["steps"]
    mode = r["mode"].split(":")[0]
    eligible = 0
    for w in workers:
        rank = w["rank"]
        calls, done, sweeps = w["test_calls"], w["test_done"], w["test_sweeps"]
        if w["thread"] or mode in ("blocking", "overlap"):
            if any((calls, done, sweeps, w["test_s"])):
                raise ValueError("unexpected polling")
            continue
        # For 4 ranks x 2 threads and the two grids in this study, a
        # primary never owns the final row of a slab. The first may wait.
        independent = w["rows"] - (rank > 0)
        checkpoints = (independent-1)//INTERVAL[r["N"]]
        if mode == "limited":
            checkpoints = min(checkpoints, 1)
        neighbors = (rank > 0) + (rank < 3)
        targets = neighbors if mode == "recv" else 2*neighbors
        eligible += steps*targets
        if not (w["test_s"] > 0 and steps <= sweeps <= steps*checkpoints
                and done <= steps*targets):
            raise ValueError("invalid polling budget")
        if mode == "some":
            if calls != sweeps:
                raise ValueError("each batch must issue exactly one MPI_Testsome")
        elif not (steps*targets+sweeps-steps <= calls <= sweeps*targets):
            raise ValueError("invalid number of individual tests")
    r["eligible"] = eligible
    r["calls"] = sum(w["test_calls"] for w in workers)
    r["sweeps"] = sum(w["test_sweeps"] for w in workers)
    r["done_pct"] = 100*sum(w["test_done"] for w in workers)/eligible if eligible else 0
    r["test_ms"] = 1000*max(w["test_s"] for w in workers)


def load(source, repeat=False, small=False):
    return load_campaign(source, list(plan(repeat, small)), WORKERS, counters)


def metrics(rows):
    return (*timing(rows), median(r["exchange_ms"] for r in rows))


def compare(a, b):
    """Use ratios of statistics. Paired counts apply to observations, not quantiles."""
    def changes(x, y):
        return [100*(p/q-1) for p, q in zip(metrics(x), metrics(y))]

    values = changes(a, b)
    batches, omitted = [], []
    for i in range(0, len(a), 6):
        batches.append(changes(a[i:i+6], b[i:i+6]))
        omitted.append(changes(a[:i]+a[i+6:], b[:i]+b[i+6:]))
    for i, name in enumerate(("median", "p90", "mpi")):
        field = "exchange_ms" if name == "mpi" else "advance_s"
        ratios = [x[field]/y[field] for x, y in zip(a, b, strict=True)]
        delta = [r[i] for r in omitted]
        yield [name, values[i], sum(r[i] < 0 for r in batches), min(delta), max(delta),
               sum(t < 1 for t in ratios), 100*(median(ratios)-1)]


def report(source, output, repeat=False, small=False):
    data = load(source, repeat, small)
    blocks = len(data)//(len(MODES)*(2 if small else 4))
    summary, batches, comparisons = [], [], []
    for n, label in (CASES[:2] if small else CASES):
        groups = {m: [data[n, label, key(n, m), i] for i in range(1, blocks+1)] for m in MODES}
        for mode, rows in groups.items():
            def mid(field):
                return median(r[field] for r in rows)

            interval = INTERVAL[n] if mode not in MODES[:2] else 0
            summary.append([n, label, mode, interval, 4, 2, 96, blocks, *metrics(rows),
                            1000*mid("total_s"), mid("post_ms"), mid("test_ms"), mid("wait_ms"),
                            mid("halo_wait_ms"), mid("step_wait_ms"), mid("calls"), mid("sweeps"),
                            rows[0]["eligible"], mid("done_pct"),
                            median(r["profile_s"]/r["advance_s"] for r in rows),
                            max(max(r["max_current"], r["profile_current"]) for r in rows),
                            max(max(r["max_previous"], r["profile_previous"]) for r in rows)])
            for i in range(0, blocks, 6):
                batches.append([i//6+1, n, label, mode, 6, *metrics(rows[i:i+6])])
            for base in ("poll", "overlap", "blocking"):
                if mode != base:
                    comparisons.extend([n, label, mode, base, *row]
                                       for row in compare(rows, groups[base]))
    output.mkdir(parents=True, exist_ok=True)
    for filename, header, values in (("summary", SUMMARY, summary), ("batches", BATCH, batches),
                                     ("compare", COMPARE, comparisons)):
        write(output/(filename+".csv"), header, values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    design = parser.add_mutually_exclusive_group()
    design.add_argument("--repeat", action="store_true")
    design.add_argument("--small", action="store_true")
    args = parser.parse_args()
    report(args.source, args.output, args.repeat, args.small)
