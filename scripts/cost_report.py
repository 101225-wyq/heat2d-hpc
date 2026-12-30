"""Reconstruct sweep predictions, validate timing records and measure prediction errors."""
import argparse
from math import exp, isclose, log2
from pathlib import Path
from statistics import median

from cost_run import CASES, METHODS
from direction_report import read, table
from selector_report import gaps
from tune_report import compare, expected as adaptive, group, profile

FIRST = (0, 1, 4, 2, 3)
ORDER = tuple(tuple((k+i) % 5 for k in row) for row in (FIRST, FIRST[::-1]) for i in range(5))
_, X, Y, OLD, NEW = METHODS
RATIOS = ("predicted_iter_ratio", "predicted_cost_ratio")


def predict(n, name, rx, ry):
    def strength(a, r):
        widths = gaps(n, name, r, a)
        _, _, span, threshold = profile(widths, False)
        peak = sorted(widths)[n//2]/min(widths)
        return span >= 3, threshold if span >= 3 else peak
    x, qx = strength("x", rx)
    y, qy = strength("y", ry)
    if not (x or y):
        raise ValueError("cost benchmark requires a sweep")
    bound = 3 if x and y else 4
    d = min(bound, max(-bound, log2(qx/qy)))
    log_gain = .037*d if x and y else .069*(int(x)-int(y))+.068*d
    return exp(-log_gain), exp(-log_gain)*289/273


def expected(n, name, rx, ry, policy):
    choice, features = adaptive(n, name, rx, ry, OLD)
    if policy == NEW:
        choice = X if predict(n, name, rx, ry)[1] < 1 else Y
    return choice, features


def summarize(samples, history):
    measured = {}
    for key, rows in group(samples, CASES).items():
        ratios = predict(*key)
        for r in rows:
            if r["method"] == NEW:
                measured[key] = tuple(float(r[k]) for k in RATIOS)
            wanted = ratios if r["method"] == NEW else (0, 0)
            if any(not isclose(float(r[k]), v, rel_tol=1e-12) for k, v in zip(RATIOS, wanted)):
                raise ValueError("sweep prediction differs from geometric reconstruction")
    records = list(compare(samples, history, CASES, METHODS, ORDER, expected))
    for key, rows in group(records, CASES).items():
        methods = {r["method"]: r for r in rows}
        x, y = methods[X], methods[Y]
        for r in rows:
            ratios = measured[key] if r["method"] == NEW else (0, 0)
            yield dict(**r, **dict(zip(RATIOS, ratios)),
                       actual_iter_ratio=x["iterations"]/y["iterations"],
                       actual_unit_ratio=x["advance_us_per_iter"]/y["advance_us_per_iter"],
                       actual_cost_ratio=x["advance_ms"]/y["advance_ms"])


def replay(data):
    samples, hist = (read(data/(k+".csv")) for k in ("samples", "history"))
    summary = list(summarize(samples, hist))
    if table(summary) != (data/"summary.csv").read_text():
        raise ValueError("summary differs from replay")
    print(len(CASES), "cases,", len(samples), "timings,", len(hist), "audited steps")
    for key in ("error", "node", "region", "global", "cumulative", "residual",
                "field_delta", "transpose_delta", "spectral_delta"):
        print(key, max(float(r[key]) for r in samples))
    errors = [[float(r["error"]) for r in rows] for rows in group(samples, CASES).values()]
    print("max error spread", max(max(e)-min(e) for e in errors))
    pairs = list(zip(*([r for r in summary if r["method"] == m] for m in (OLD, NEW))))
    for name, subset in (("prior", [p for p in pairs if p[0]["split"] == "prior"]),
                         ("holdout", [p for p in pairs if p[0]["split"] == "holdout"]),
                         ("switched", [p for p in pairs if p[0]["chosen"] != p[1]["chosen"]]),
                         ("all", pairs)):
        for rows in zip(*subset):
            print(name, rows[0]["method"], sum(r["chosen"] == r["best_fixed"] for r in rows),
                  "of", len(rows), "best picks, sum iterations", sum(r["iterations"] for r in rows),
                  "sum medians (ms)", sum(r["total_ms"] for r in rows),
                  "median selection (us)", median(r["selection_us"] for r in rows))
        for key in ("iter_ratio", "cost_ratio"):
            diffs = [abs(r["predicted_"+key]-r["actual_"+key]) for _, r in subset]
            if diffs:
                print(name, key, "median and max absolute errors", median(diffs), max(diffs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    replay(parser.parse_args().data)
