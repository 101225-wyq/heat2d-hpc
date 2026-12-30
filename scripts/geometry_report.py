"""Reconstruct the two policies from independent interval indices and the frozen probes."""
import argparse
from functools import lru_cache
from math import exp, isclose
from pathlib import Path
from statistics import median

from cost_report import ORDER, RATIOS, predict as baseline, expected as old_choice
from direction_report import read, table
from geometry_fit import controls, fit, TRAINING
from geometry_run import CASES, METHODS
from selector_report import indices
from tune_report import compare, group

_, X, Y, OLD, NEW = METHODS


@lru_cache(maxsize=1)
def coefficients():
    return fit(controls(read(TRAINING)))


def interpolation(n, name, rx, ry):
    # Deliberately use the generator parameters, not the C++ cut estimator.
    x, y = (indices(n, name, axis) for axis in "xy")
    k = len(x)
    if not (28 <= n <= 36 and k in (3, 4) and len(y) == k):
        return None
    for run in (x, y):
        wall = min(run[0], n-1-run[-1])
        if run[-1]-run[0]+1 != k or not 3*n <= 16*wall <= 5*n:
            return None
    weak, strong = sorted((rx, ry))
    # Solve for the convex combination of (16,8), (24,16) and (32,16).
    if not 8 <= weak <= 16 or not weak+8 <= strong <= 2*weak:
        return None
    def knot(size):
        f = coefficients()
        return ((16-weak)*f[k, size, 16, 8]+(2*weak-strong)*f[k, size, 24, 16]
                +(strong-weak-8)*f[k, size, 32, 16])/8
    lo = 28 if n <= 32 else 32
    gain = ((lo+4-n)*knot(lo)+(n-lo)*knot(lo+4))/4
    return gain if rx > ry else -gain


def predict(n, name, rx, ry, method):
    gain = interpolation(n, name, rx, ry) if method == NEW else None
    if gain is not None:
        return exp(-gain), exp(-gain)*289/273, 1
    if method in (OLD, NEW):
        return (*baseline(n, name, rx, ry), 0)
    return 0., 0., 0


def expected(n, name, rx, ry, method):
    _, features = old_choice(n, name, rx, ry, OLD)
    return (X if predict(n, name, rx, ry, method)[1] < 1 else Y), features


RECHECK = tuple(c for c in reversed(CASES) if expected(*c[:4], OLD)[0] != expected(*c[:4], NEW)[0])


def summarize(samples, history):
    measured = {}
    for key, rows in group(samples, CASES).items():
        forecasts = {m: predict(*key, m) for m in METHODS}
        for r in rows:
            m = r["method"]
            if m not in forecasts:
                raise ValueError("unexpected method")
            values = tuple(float(r[k]) for k in RATIOS)
            active = int(r["geometry_used"])
            if (active != forecasts[m][-1] or
                    any(not isclose(a, b, rel_tol=1e-12) for a, b in zip(values, forecasts[m]))):
                raise ValueError("bad interval fit or prediction")
            measured[key, m] = (*values, active)
    records = list(compare(samples, history, CASES, METHODS, ORDER, expected))
    for key, rows in group(records, CASES).items():
        methods = {r["method"]: r for r in rows}
        x, y = methods[X], methods[Y]
        for r in rows:
            ri, rt, active = measured[key, r["method"]]
            yield dict(**r, predicted_iter_ratio=ri, predicted_cost_ratio=rt, geometry_used=active,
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
    print("geometry used", sum(r["geometry_used"] for r in summary), "switches", len(RECHECK))
    for split in ("prior", "holdout", "all"):
        for m in (OLD, NEW):
            rows = [r for r in summary if r["method"] == m and split in (r["split"], "all")]
            print(split, m, sum(r["chosen"] == r["best_fixed"] for r in rows), "best of", len(rows),
                  "iterations", sum(r["iterations"] for r in rows),
                  "sum median ms", sum(r["total_ms"] for r in rows),
                  "median selection us", median(r["selection_us"] for r in rows))
            for key in ("iter_ratio", "cost_ratio"):
                delta = [abs(r["predicted_"+key]-r["actual_"+key]) for r in rows]
                print(key, "absolute error mean/median/max", sum(delta)/len(delta), median(delta), max(delta))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, required=True)
    replay(p.parse_args().data)
