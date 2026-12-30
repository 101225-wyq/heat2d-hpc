"""Check progress counters and replay the scan or its independent confirmation."""
import argparse
from pathlib import Path
from statistics import median, quantiles

from mixed_hybrid_report import read, write
from mixed_overlap_report import load_campaign
from mixed_progress_run import CASES, DESIGN, WORKERS, modes, plan, select

SUMMARY = ("N layout mode ranks threads steps blocks median_ms p90_ms total_ms mpi_ms "
           "post_ms wait_ms test_ms halo_ms step_ms calls sweeps done_pct profile_ratio "
           "ratio_overlap wins_overlap ratio_blocking wins_blocking mpi_ratio mpi_wins "
           "max_current max_previous").split()
BATCH = ("batch N layout mode blocks median_ms p90_ms mpi_ms ratio_overlap wins_overlap").split()


def counters(r, workers):
    steps = r["steps"]
    interval = int(r["mode"][4:]) if r["mode"].startswith("poll") else 0
    eligible = 0
    for w in workers:
        p = w["rank"]
        requests = 2*((p > 0)+(p < 3))
        if not w["thread"]:
            eligible += steps*requests
        # 4x2 on N+1 rows. Thread 0 owns at least 32 rows and never
        # reaches its rank's final row. Its first row can touch a cut.
        independent = w["rows"]-(p > 0)
        checks = (independent-1)//interval if interval and not w["thread"] else 0
        calls, done, sweeps = w["test_calls"], w["test_done"], w["test_sweeps"]
        if checks == 0:
            if any((w["test_s"], calls, done, sweeps)):
                raise ValueError("polling outside an eligible chunk")
        elif not (steps <= sweeps <= steps*checks and w["test_s"] > 0
                  and steps*requests+sweeps-steps <= calls <= sweeps*requests
                  and done <= steps*requests):
            raise ValueError("impossible MPI_Test totals")
    r["calls"] = sum(w["test_calls"] for w in workers)
    r["sweeps"] = sum(w["test_sweeps"] for w in workers)
    r["done_pct"] = 100*sum(w["test_done"] for w in workers)/eligible
    r["test_ms"] = 1000*max(w["test_s"] for w in workers)


def load(source, screen=None, repeat=False):
    design, = read(source/"design.csv", DESIGN)
    small, large = design["small"], design["large"]
    expected = select(screen) if screen else (0, 0)
    if ((small, large) != expected or design["blocks"] != (36 if screen else 24)):
        raise ValueError("campaign does not match the locked design")
    return design, load_campaign(source, list(plan(small, large, repeat)), WORKERS, counters)


def timing(rows):
    times = [1000*r["advance_s"] for r in rows]
    return median(times), quantiles(times, n=10, method="inclusive")[-1]


def robustness(data, small, large):
    """Leave one balanced six-job batch out. Ranges are not confidence intervals."""
    result = []
    for n, label in CASES:
        candidate = modes(n, small, large)[-1]
        for base in ("blocking", "overlap"):
            def compare(indices):
                changes = []
                a, b = [[data[n, label, m, i] for i in indices] for m in (candidate, base)]
                for x, y in zip(timing(a), timing(b)):
                    changes.append(100*(x/y-1))
                changes.append(100*(median(r["exchange_ms"] for r in a) /
                                    median(r["exchange_ms"] for r in b)-1))
                return changes

            groups = [compare(range(6*j+1, 6*j+7)) for j in range(6)]
            omitted = [compare([i for i in range(1, 37) if (i-1)//6 != j]) for j in range(6)]
            changes = compare(range(1, 37))
            for k, key in enumerate(("median", "p90", "mpi")):
                values = [row[k] for row in omitted]
                result.append([n, label, candidate, base, key, changes[k],
                               sum(row[k] < 0 for row in groups), min(values), max(values)])
    return result


def report(source, output, screen=None, repeat=False):
    design, data = load(source, screen, repeat)
    blocks = design["blocks"]
    summary, batches = [], []
    for n, label in CASES:
        for mode in modes(n, design["small"], design["large"]):
            rows = [data[n, label, mode, b] for b in range(1, blocks+1)]

            def paired(group, base="overlap", key="advance_s"):
                ratios = [r[key]/data[n, label, base, r["block"]][key] for r in group]
                return median(ratios), sum(x < 1 for x in ratios)

            def mid(key):
                return median(r[key] for r in rows)

            summary.append([n, label, mode, 4, 2, 96, blocks, *timing(rows),
                            1000*mid("total_s"), mid("exchange_ms"), mid("post_ms"),
                            mid("wait_ms"), mid("test_ms"), mid("halo_wait_ms"),
                            mid("step_wait_ms"), mid("calls"), mid("sweeps"), mid("done_pct"),
                            median(r["profile_s"]/r["advance_s"] for r in rows),
                            *paired(rows), *paired(rows, "blocking"), *paired(rows, key="exchange_ms"),
                            max(max(r["max_current"], r["profile_current"]) for r in rows),
                            max(max(r["max_previous"], r["profile_previous"]) for r in rows)])
            for j in range(0, blocks, 6):
                group = rows[j:j+6]
                batches.append([1+j//6, n, label, mode, len(group), *timing(group),
                                median(r["exchange_ms"] for r in group), *paired(group)])
    output.mkdir(parents=True, exist_ok=True)
    write(output/"summary.csv", SUMMARY, summary)
    write(output/"batches.csv", BATCH, batches)
    if screen:
        fields = "N layout mode base metric change_pct better_batches omit_min_pct omit_max_pct"
        write(output/"robustness.csv", fields.split(), robustness(data, design["small"], design["large"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--screen", type=Path, help="scan summary.csv required for confirmation")
    parser.add_argument("--repeat", action="store_true", help="verify the fully balanced repeat")
    args = parser.parse_args()
    report(args.source, args.output, args.screen, args.repeat)
    if not args.screen:
        print("Selected intervals (256, 1024)", select(args.output/"summary.csv"))
