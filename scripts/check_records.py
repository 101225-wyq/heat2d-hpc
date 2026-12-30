"""Recompute the cache experiment comparisons from raw CSV using Python 3."""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import median


def rows(path):
    with path.open(newline="") as stream:
        for r in csv.DictReader(stream):
            if not 0 <= float(r["max_abs_diff"]) <= 1e-12:
                raise ValueError(f"{path}: invalid field")
            yield r


def samples(path, count, steps, keys):
    result = defaultdict(dict)
    for row in rows(path):
        key = int(row["n"]), row["variant"], int(row["threads"]), int(row["depth"])
        trial = int(row["repeat"])
        elapsed = float(row["seconds"])
        if (not 0 < elapsed < math.inf or int(row["steps"]) != steps or
                trial in result[key] or not 1 <= trial <= count):
            raise ValueError(f"{path}: invalid timing record")
        result[key][trial] = elapsed
    if set(result) != keys or any(len(values) != count for values in result.values()):
        raise ValueError(f"{path}: missing samples")
    return result


def compare(directory):
    # Balance the order of the two OpenMP variants over ten repetitions.
    for mode, steps, count, variants in [
        ("serial", 120, 5, [("serial", 1, 0)] + [("blocked", 1, d) for d in (1, 2, 4, 8)]),
        ("omp", 300, 10, [("omp", 16, 0), ("local", 16, 0)]),
    ]:
        path = directory / f"{mode}.csv"
        data = samples(path, count, steps, {(2048, *v) for v in variants})
        for row in rows(path):
            idx = (int(row["position"]) - 1 + int(row["repeat"])) % len(variants)
            if variants[idx] != (row["variant"], int(row["threads"]), int(row["depth"])):
                raise ValueError(f"{path}: unexpected variant order")
        base = data[2048, *variants[0]]
        for variant in variants:
            current = data[2048, *variant]
            t = current.values()
            saves = 100 * (1 - median(t) / median(base.values()))
            wins = sum(current[i] < base[i] for i in base)
            print(f"{variant} ms {median(t)*1000:.3f} [{min(t)*1000:.3f}, {max(t)*1000:.3f}]"
                  f" time reduction {saves:.2f}% faster pairs {wins}/{count}")


def counters(path, sizes, depth):
    fields = ["cycles", "instructions", "cache_references", "cache_misses"]
    data = defaultdict(dict)
    for row in rows(path):
        key = int(row["n"]), int(row["depth"])
        trial = int(row["repeat"])
        events = [int(row[f]) for f in fields]
        if (trial in data[key] or not 1 <= trial <= 5 or int(row["steps"]) != 60
                or int(row["enabled_ns"]) <= 0 or row["enabled_ns"] != row["running_ns"]
                or min(events[:2]) <= 0 or min(events) < 0):
            raise ValueError(f"{path}: invalid counter group")
        data[key][trial] = events
    if set(data) != {(n, d) for n in sizes for d in (0, depth)}:
        raise ValueError(f"{path}: unexpected configurations")
    print("N depth", *fields, "(median per update)")
    for (n, d), trials in sorted(data.items()):
        if len(trials) != 5:
            raise ValueError(f"{path}: incomplete group")
        print(n, d, *(f"{median(v)/(60*n*n):.6f}" for v in zip(*trials.values())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    top = parser.parse_args().directory
    compare(top / "confirmation")
    counters(top / "counters.csv", (1024, 2048), 4)
    counters(top / "confirmation/counters.csv", (2048,), 8)
