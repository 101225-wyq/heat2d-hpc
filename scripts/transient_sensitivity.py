"""Offline price sensitivity and paired Williams-block resampling. No new solves."""
import argparse
from pathlib import Path
from random import Random
from statistics import median

from direction_report import read
from transient_fit import ROOT, X, Y, OLD, NEW
from transient_report import timing_groups
from transient_run import CASES

MAIN = ("forward", "reverse")


def policies(rows):
    def action(r, model, price):
        return "X" if float(r[model+"_iter"])*price < 1 else "Y"
    for model in ("old", "new"):
        for price in (289/273, 1.07306):
            axes = [action(r, model, price) for r in rows]
            total = sum(float(r[a.lower()+"_ms"]) for a, r in zip(axes, rows))
            hits = sum(a == r["best"] for a, r in zip(axes, rows))
            print(model, price, "X choices", axes.count("X"), "hits", hits, "fixed sum", total)
    print("per-case fixed minimum sum", sum(min(float(r["x_ms"]), float(r["y_ms"])) for r in rows))


def resample(samples, cases, batches, before, after, repeats=5000):
    # Resample only within a batch and case, preserving all four order positions
    # and both method observations from every selected round.
    rng = Random(126)
    def times(b, case, method):
        return [int(r["total_ns"]) for r in samples[b, case, method]]
    matrix = []
    for case in cases:
        strata = []
        for b in batches:
            pairs = list(zip(times(b, case, before), times(b, case, after)))
            strata.append([pairs[i:i+4] for i in range(0, len(pairs), 4)])
        matrix.append(strata)
    estimates = []
    for _ in range(repeats):
        old = new = 0
        for strata in matrix:
            draws = [pair for blocks in strata for _ in blocks for pair in rng.choice(blocks)]
            a, b = zip(*draws)
            old += median(a)
            new += median(b)
        estimates.append(100*(1-new/old))
    estimates.sort()
    print(len(cases), before, after, "saved % 2.5/97.5 percentiles",
          estimates[repeats//40-1], estimates[-repeats//40-1])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT/"transient")
    data = p.parse_args().data
    policies(read(data/"summary.csv"))
    samples = timing_groups(read(data/"samples.csv"))
    resample(samples, CASES, MAIN, OLD, NEW)
    resample(samples, CASES, MAIN, Y, NEW)
    for case in CASES[:2]:
        print("prior", case)
        for a, b in ((OLD, NEW), (X, Y)):
            resample(samples, [case], MAIN+("prior",), a, b)
