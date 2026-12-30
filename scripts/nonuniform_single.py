"""Paired 4x1 comparison of the original and elided barriers with MPI as control."""
import argparse
import csv
from itertools import permutations, product
from math import isfinite
from pathlib import Path
from random import Random
from statistics import mean
from tempfile import TemporaryDirectory

from nonuniform_hybrid_report import (BATCHES, BLOCKS, DRAWS, FIELDS, SIZES, STEPS,
                                      TIMES, TRIALS, quantile, stats, validate_phases)
from nonuniform_hybrid_run import command, configuration, idle_window

CASES = ("before", "after", "mpi")
HEADER = [*FIELDS[:3], "variant", "attempt", "mean_busy", "peak_busy", *FIELDS[3:]]


def plan():
    rng = Random(102)
    for batch in BATCHES:
        orders = list(permutations(CASES))
        rng.shuffle(orders)
        for block, order in enumerate(orders, 1):
            for slot, variant in enumerate(order, 1):
                yield batch, block, slot, variant, SIZES if (batch+block) % 2 else SIZES[::-1]


def collect(before, after, out, cpus):
    baseline, _ = configuration(before, cpus)
    candidate, _ = configuration(after, cpus, skip=True)

    def common(flags):
        return [x for x in flags if not x.startswith("HEAT2D_NONUNIFORM_SKIP_SOLO_BARRIERS:")]

    if common(baseline) != common(candidate):
        raise ValueError("expected identical build options except for the barrier switch")
    out.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory(dir=after) as refs, (out/"runs.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HEADER)
        command(before, refs, cpus, "ref", SIZES)
        for b, j, slot, name, sizes in plan():
            load = idle_window(cpus)
            rows = command(before if name == "before" else after, refs, cpus,
                           "mpi" if name == "mpi" else "h41", sizes)
            for row in csv.reader(rows):
                w.writerow([b, j, slot, name, *load, *row])
            f.flush()
            if slot == 3:
                print(b, j, flush=True)


def read(path):
    plain, probes = {}, {}
    with path.open(newline="") as f:
        rows = csv.DictReader(f, strict=True)
        if rows.fieldnames != HEADER:
            raise ValueError("invalid header")
        for b, j, slot, name, sizes in plan():
            case = "mpi" if name == "mpi" else "h41"
            load = set()
            for n in sizes:
                times = []
                for trial, profile in ((1, 0), (2, 0), (3, 0), (1, 1)):
                    row = next(rows, None)
                    if (row is None or None in row or None in row.values()
                            or [row[k] for k in (*HEADER[:4], *FIELDS[3:8])]
                            != list(map(str, (b, j, slot, name, trial, profile, case, n, STEPS)))):
                        raise ValueError("incomplete or out-of-order campaign")
                    attempt, avg, peak = int(row["attempt"]), float(row["mean_busy"]), float(row["peak_busy"])
                    if not (1 <= attempt <= 30 and 0 <= avg <= .05 and avg <= peak <= min(.25, 4*avg+1e-14)):
                        raise ValueError("invalid idle window")
                    load.add((attempt, avg, peak))
                    r = {k: float(row[k]) for k in (*TIMES, "current", "previous")}
                    if (not all(isfinite(1000*v) and v >= 0 for v in r.values()) or r["seconds"] <= 0
                            or max(r["current"], r["previous"]) > 1e-12):
                        raise ValueError("invalid time or field")
                    validate_phases(r, case, profile, rows.line_num)
                    if profile:
                        if name == "after" and (r["barrier"] or r["team_wait"]):
                            raise ValueError("single thread still waits")
                        probes[b, j, name, n] = r["barrier"]
                    else:
                        times.append(r["seconds"])
                plain[b, j, name, n] = times
            if len(load) != 1:
                raise ValueError("inconsistent launch")
        if next(rows, None) is not None:
            raise ValueError("extra samples")
    return plain, probes


def table(path):
    plain, probes = read(path)
    for label in (*BATCHES, "all"):
        batches = BATCHES if label == "all" else (label,)
        ids = list(product(batches, BLOCKS))
        for n in SIZES:
            groups = {case: {i: plain[i+(case, n)] for i in ids} for case in CASES}
            full = [stats(groups[c], ids) for c in CASES]
            draws = [[], []]
            rng = Random(10201)
            for _ in range(DRAWS):
                blocks = [(b, rng.choice(BLOCKS)) for b in batches for _ in BLOCKS]
                base, fast = (stats(groups[c], blocks) for c in CASES[:2])
                for d, a, z in zip(draws, base, fast, strict=True):
                    d.append(100*(1-z/a))
            for k, metric in enumerate(("median", "p90")):
                a, z, m = (1000*v[k] for v in full)
                ordered = sorted(draws[k])
                yield dict(batch=label, n=n, metric=metric, before_ms=a, after_ms=z, mpi_ms=m,
                           saved_pct=100*(1-z/a), low_pct=quantile(ordered, .025),
                           high_pct=quantile(ordered, .975),
                           before_barrier_mean_ms=1000*mean(probes[i+("before", n)] for i in ids))


def replay(out):
    rows = list(table(out/"runs.csv"))
    with (out/"comparison.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--builds", nargs=2, type=Path, metavar=("BEFORE", "AFTER"))
    parser.add_argument("--cpus", type=int, nargs=4, default=[0, 2, 4, 6])
    args = parser.parse_args()
    if args.builds:
        collect(*args.builds, args.output, args.cpus)
    replay(args.output)
