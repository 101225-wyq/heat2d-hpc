"""Replay the matched nonuniform hybrid campaign with the Python standard library."""
import argparse
import csv
from itertools import combinations, permutations, product
from math import fsum, isclose, isfinite
from pathlib import Path
from random import Random
from statistics import mean, median

from nonuniform_report import BATCHES, DRAWS, SIZES, STEPS, TRIALS, quantile, stats

LAYOUTS = {"serial": (1, 1), "omp": (1, 4), "mpi": (4, 1),
           "h14": (1, 4), "h22": (2, 2), "h41": (4, 1)}
CASES = tuple(LAYOUTS)
BLOCKS = range(1, len(CASES)+1)
PAIRS = tuple(combinations(CASES, 2))
INTERNAL = ("setup", "compute", "agreement", "barrier", "halo", "reduce")
TRANSFER = ("scatter", "gather")
TEAM = ("team_compute", "team_wait")
TIMES = ("seconds", *INTERNAL, *TRANSFER, *TEAM)
FIELDS = ["batch", "block", "slot", "trial", "profile", "backend", "n", "steps",
          *TIMES, "current", "previous"]


def validate_phases(r, case, profile, line):
    active, optional = set(), set()
    if profile:
        active.update(("setup", "compute"))
        if case not in ("serial", "omp"):
            active.update(("agreement", *TRANSFER))
            if LAYOUTS[case][0] > 1:
                active.update(("halo", "reduce"))
        if case == "omp" or case.startswith("h"):
            active.add("barrier")
        if case.startswith("h"):
            active.update(TEAM)
        # A single rank may return immediately from a collective. A team
        # of one can also see a zero-length barrier on a coarse clock.
        if case == "h14":
            optional.update(("agreement", *TRANSFER))
        if case == "h41":
            optional.update(("barrier", "team_wait"))
    for k in TIMES[1:]:
        if k not in optional and bool(r[k]) != (k in active):
            raise ValueError(f"line {line}: inconsistent {case} phase {k}")
    # Main-thread phases and thread means are different clocks. Each is
    # bounded by elapsed time, but they must never be added to one another.
    for clocks in (INTERNAL, ("setup", "agreement", *TEAM)):
        if fsum(r[k] for k in clocks) > r["seconds"]+2e-8:
            raise ValueError(f"line {line}: phases exceed advance time")
    if profile and case.startswith("h"):
        threads = LAYOUTS[case][1]
        for key, primary in zip(TEAM, ("compute", "barrier"), strict=True):
            if (r[key]*threads+2e-8 < r[primary]
                    or (threads == 1 and not isclose(r[key], r[primary], abs_tol=2e-8))):
                raise ValueError(f"line {line}: inconsistent {case} thread average {key}")


def read(path):
    samples, order = {}, {}
    with path.open(newline="") as f:
        reader = csv.reader(f, strict=True)
        if next(reader, None) != FIELDS:
            raise ValueError("unexpected samples.csv header")
        for line, raw in enumerate(reader, 2):
            if len(raw) != len(FIELDS):
                raise ValueError(f"line {line}: wrong field count")
            batch, block, slot, trial, profile = map(int, raw[:5])
            case = raw[5]
            n, steps = map(int, raw[6:8])
            key = batch, block, case, n, profile, trial
            if (batch not in BATCHES or block not in BLOCKS or slot not in BLOCKS
                    or case not in CASES or n not in SIZES or steps != STEPS or key in samples
                    or (profile, trial) not in ((0, 1), (0, 2), (0, 3), (1, 1))):
                raise ValueError(f"line {line}: invalid or duplicate case")
            if order.setdefault((batch, block, slot), case) != case:
                raise ValueError(f"line {line}: inconsistent slot within block")
            r = dict(zip(FIELDS[8:], map(float, raw[8:]), strict=True))
            if (not all(v >= 0 and isfinite(1000*v) for v in r.values())
                    or r["seconds"] <= 0 or max(r["current"], r["previous"]) > 1e-12):
                raise ValueError(f"line {line}: invalid timing or two-buffer error")
            validate_phases(r, case, profile, line)
            samples[key] = r
    if len(samples) != len(BATCHES)*len(BLOCKS)*len(CASES)*len(SIZES)*(len(TRIALS)+1):
        raise ValueError("incomplete benchmark")
    for b in BATCHES:
        rows = [[order[b, j, k] for k in BLOCKS] for j in BLOCKS]
        if any(set(col) != set(CASES) for col in zip(*rows, strict=True)):
            raise ValueError(f"unbalanced slots in batch {b}")
        pairs = {pair for row in rows for pair in zip(row, row[1:])}
        if pairs != set(permutations(CASES, 2)):
            raise ValueError(f"unbalanced adjacent pairs in batch {b}")
    return samples


def estimates(groups, ids):
    cells = {case: stats(groups[case], ids) for case in CASES}
    for before, after in PAIRS:
        for ref, trial in zip(cells[before], cells[after], strict=True):
            yield 100*(1-trial/ref)


def effects(groups, batches, label, n, ids):
    # Draw complete blocks within each batch. Preserve all six backends,
    # all three plain trials and the multiplicities of repeated blocks.
    points = list(estimates(groups, ids))
    draws = [[] for _ in points]
    rng = Random(10101)
    for _ in range(DRAWS):
        sample = [(b, rng.choice(BLOCKS)) for b in batches for _ in BLOCKS]
        for values, gain in zip(draws, estimates(groups, sample), strict=True):
            values.append(gain)
    for i, ((before, after), metric) in enumerate(product(PAIRS, ("median", "p90"))):
        ordered = sorted(draws[i])
        yield dict(batch=label, n=n, before=before, after=after, metric=metric,
                   saved_pct=points[i], low_pct=quantile(ordered, .025),
                   high_pct=quantile(ordered, .975))


def phases(common, rows, mid):
    avg = {k: mean(r[k] for r in rows) for k in TIMES}
    total = avg["seconds"]
    avg["other"] = max(0., total-fsum(avg[k] for k in INTERNAL))
    rec = dict(**common, profiles=len(rows), mean_ms=1000*total,
               profile_ratio=median(r["seconds"] for r in rows)/mid)
    # Transfer is outside advance. Thread averages are separate diagnostics.
    for k in (*INTERNAL, "other", *TRANSFER, *TEAM):
        rec[k+"_ms"] = 1000*avg[k]
        if k not in TRANSFER:
            rec[k+"_pct"] = 100*avg[k]/total
    return rec


def tables(samples):
    out = {"summary": [], "effects": [], "phases": []}
    for label in (*BATCHES, "all"):
        batches = BATCHES if label == "all" else (label,)
        ids = list(product(batches, BLOCKS))
        for n in SIZES:
            groups = {case: {j: [samples[j+(case, n, 0, t)]["seconds"] for t in TRIALS]
                             for j in ids} for case in CASES}
            for case, (ranks, threads) in LAYOUTS.items():
                common = dict(batch=label, n=n, backend=case)
                mid, high = stats(groups[case], ids)
                speed = median(a/b for j in ids
                               for a, b in zip(groups["serial"][j], groups[case][j], strict=True))
                out["summary"].append(dict(**common, ranks=ranks, threads=threads,
                                           samples=len(ids)*len(TRIALS),
                                           median_ms=1000*mid, p90_ms=1000*high,
                                           mnodes_s=(n+1)**2*STEPS/mid/1e6,
                                           speedup=speed, efficiency_pct=100*speed/(ranks*threads)))
                rows = [samples[j+(case, n, 1, 1)] for j in ids]
                out["phases"].append(phases(common, rows, mid))
            out["effects"].extend(effects(groups, batches, label, n, ids))
    for name, records in out.items():
        if any(not isfinite(v) for r in records for v in r.values() if isinstance(v, float)):
            raise ValueError(f"non-finite statistic in {name}")
    return out


def report(directory):
    for name, records in tables(read(directory/"samples.csv")).items():
        with (directory/(name+".csv")).open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=records[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    report(parser.parse_args().directory)
