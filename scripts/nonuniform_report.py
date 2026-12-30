"""Replay the paired nonuniform benchmark. Uses only the Python standard library."""
import argparse
import csv
from itertools import product
from math import fsum, isfinite
from pathlib import Path
from random import Random
from statistics import mean, median

CASES = (*product(("serial", "omp", "mpi"), ("base", "packed")), ("mpi", "batch"), ("mpi", "both"))
PAIRS = (("serial", "base", "packed"), ("omp", "base", "packed"),
         ("mpi", "base", "packed"), ("mpi", "base", "batch"),
         ("mpi", "packed", "both"), ("mpi", "base", "both"))
SIZES = (64, 256, 1024)
BATCHES = (1, 2)
BLOCKS = range(1, 9)
TRIALS = (1, 2, 3)
STEPS, DRAWS = 96, 3000
INTERNAL = ("setup", "compute", "wait", "halo", "reduce", "checkpoint")
TIMES = ("seconds", *INTERNAL, "scatter", "gather")
FIELDS = ["batch", "block", "slot", "trial", "profile", "backend", "variant",
          "n", "steps", *TIMES, "current", "previous"]


def read(path):
    samples, positions, order = {}, {}, {}
    with path.open(newline="") as f:
        reader = csv.reader(f, strict=True)
        if next(reader, None) != FIELDS:
            raise ValueError("unexpected samples.csv header")
        for line, raw in enumerate(reader, 2):
            if len(raw) != len(FIELDS):
                raise ValueError(f"line {line}: wrong field count")
            batch, block, slot, trial, profile = map(int, raw[:5])
            case = backend, variant = tuple(raw[5:7])
            n, steps = map(int, raw[7:9])
            key = batch, block, case, n, profile, trial
            if (batch not in BATCHES or block not in BLOCKS or slot not in BLOCKS
                    or case not in CASES or n not in SIZES or steps != STEPS
                    or (profile, trial) not in ((0, 1), (0, 2), (0, 3), (1, 1))
                    or key in samples):
                raise ValueError(f"line {line}: duplicate or invalid case")
            if (positions.setdefault((batch, block, case), slot) != slot
                    or order.setdefault((batch, block, slot), case) != case):
                raise ValueError(f"line {line}: inconsistent slot within block")
            r = dict(zip(FIELDS[9:], map(float, raw[9:]), strict=True))
            if (not all(v >= 0 and isfinite(1000*v) for v in r.values())
                    or r["seconds"] <= 0 or max(r["current"], r["previous"]) > 1e-12):
                raise ValueError(f"line {line}: invalid timing or two-buffer error")
            if not profile:
                if any(r[k] for k in TIMES[1:]):
                    raise ValueError(f"line {line}: unexpected instrumentation in timed run")
            else:
                if (not r["compute"] or not r["setup"]
                        or fsum(r[k] for k in INTERNAL) > r["seconds"]*1.001+2e-8
                        or (backend == "serial" and r["wait"])
                        or (backend != "serial" and not r["wait"])
                        or (backend == "mpi") != bool(r["halo"] and r["reduce"]
                                                     and r["scatter"] and r["gather"])
                        or (backend != "mpi" and any(r[k] for k in ("halo", "reduce", "scatter", "gather")))
                        or (variant in ("batch", "both")) != bool(r["checkpoint"])):
                    raise ValueError(f"line {line}: inconsistent phase timings")
            samples[key] = r
    if len(samples) != len(BATCHES)*len(BLOCKS)*len(CASES)*len(SIZES)*(len(TRIALS)+1):
        raise ValueError("incomplete benchmark")
    for batch, case in product(BATCHES, CASES):
        if {positions[batch, b, case] for b in BLOCKS} != set(BLOCKS):
            raise ValueError(f"unbalanced slots in batch {batch} for {case}")
    return samples


def quantile(ordered, p):
    """Linearly interpolate at (len-1)*p in sorted observations."""
    x = p*(len(ordered)-1)
    i = int(x)
    return ordered[i]+(x-i)*(ordered[min(i+1, len(ordered)-1)]-ordered[i])


def stats(group, ids):
    times = sorted(t for block in ids for t in group[block])
    return median(times), quantile(times, 0.90)


def estimates(groups, ids):
    cells = {case: stats(values, ids) for case, values in groups.items()}
    for backend, before, after in PAIRS:
        for ref, trial in zip(cells[backend, before], cells[backend, after]):
            yield 100*(1-trial/ref)


def effects(groups, batches, label, n, ids):
    # Resample blocks within each batch. All variants and all three plain
    # trials in the selected block travel together, even on a repeated draw.
    points = list(estimates(groups, ids))
    draws = [[] for _ in points]
    rng = Random(9901)
    for _ in range(DRAWS):
        sample = [(b, rng.choice(BLOCKS)) for b in batches for _ in BLOCKS]
        for values, gain in zip(draws, estimates(groups, sample), strict=True):
            values.append(gain)
    for i, (pair, metric) in enumerate(product(PAIRS, ("median", "p90"))):
        ordered = sorted(draws[i])
        yield dict(batch=label, n=n, backend=pair[0], before=pair[1], after=pair[2],
                   metric=metric, saved_pct=points[i], low_pct=quantile(ordered, .025),
                   high_pct=quantile(ordered, .975))


def tables(samples):
    out = {"summary": [], "effects": [], "phases": []}
    for label in (*BATCHES, "all"):
        batches = BATCHES if label == "all" else (label,)
        ids = list(product(batches, BLOCKS))
        for n in SIZES:
            groups = {case: {j: [samples[j+(case,n,0,t)]["seconds"] for t in TRIALS]
                             for j in ids} for case in CASES}
            for case in CASES:
                backend, variant = case
                # A batched MPI run has the same local stencil as the baseline.
                kernel = "base" if variant in ("base", "batch") else "packed"
                ref = groups["serial", kernel]
                values = groups[case]
                speed = median(a/b for j in ids for a, b in zip(ref[j], values[j]))
                mid, high = stats(values, ids)
                common = dict(batch=label, n=n, backend=backend, variant=variant)
                out["summary"].append(dict(**common, samples=len(ids)*len(TRIALS),
                                           median_ms=1000*mid, p90_ms=1000*high,
                                           mnodes_s=(n+1)**2*STEPS/mid/1e6,
                                           serial_kernel=kernel, speedup=speed))
                rows = [samples[j+(case,n,1,1)] for j in ids]
                avg = {k: mean(r[k] for r in rows) for k in TIMES}
                # Ratios of means are additive. Scatter/gather lie outside
                # advance and therefore have times but no percentage.
                total = avg["seconds"]
                avg["other"] = total-fsum(avg[k] for k in INTERNAL)
                rec = dict(**common, profiles=len(rows), mean_ms=1000*total,
                           profile_ratio=median(r["seconds"] for r in rows)/mid)
                for k in (*INTERNAL, "other"):
                    rec[k+"_ms"] = 1000*avg[k]
                    rec[k+"_pct"] = 100*avg[k]/total
                for k in ("scatter", "gather"):
                    rec[k+"_ms"] = 1000*avg[k]
                out["phases"].append(rec)
            out["effects"].extend(effects(groups, batches, label, n, ids))
    return out


def report(directory):
    output = tables(read(directory/"samples.csv"))
    for name, records in output.items():
        if any(not isfinite(v) for r in records for v in r.values() if isinstance(v, float)):
            raise ValueError(f"non-finite statistic in {name}")
        with (directory/(name+".csv")).open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=records[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    report(parser.parse_args().directory)
