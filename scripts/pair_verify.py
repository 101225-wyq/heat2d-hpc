"""Reconstruct both final layers and certify pair weights independently of the solver."""
import argparse
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment, linprog

from accuracy_modes import discrete_axes
from pair_report import gaps, score, read, summarize, table, replay
from pair_run import CASES, METHODS, VAR_CASES, VAR_METHODS


def assignment(widths):
    # Even-indexed nodes on one side, odd-indexed on the other. Complete
    # any partial matching with zero-weight assignments. Only adjacent
    # nodes have positive weights. Each cut has unit total face length.
    n = len(widths)
    a = np.zeros((n//2+1, (n+1)//2))
    for i, h in enumerate(widths):
        a[(i+1)//2, i//2] = 1/h
    return float(a[linear_sum_assignment(a, maximize=True)].sum())


def relaxation(widths):
    # An edge is selected when its two endpoints share a segment. No
    # three consecutive edges can all be selected in a 3-node partition.
    # Relaxing binary variables to [0,1] gives an independent upper bound.
    n = len(widths)
    a = np.zeros((n-2, n))
    for i in range(n-2):
        a[i, i:i+3] = 1
    result = linprog(-1/np.array(widths), A_ub=a, b_ub=np.full(n-2, 2.),
                     bounds=(0, 1), method="highs")
    if not result.success:
        raise ValueError(result.message)
    return float(-result.fun)


def pairs(folder, n, layout, limit=2):
    records = read(folder/("segments.csv" if limit == 3 else "pairs.csv"))
    bound = relaxation if limit == 3 else assignment
    if any(r["axis"] not in ("x", "y") for r in records):
        raise ValueError("unknown axis")
    for axis in ("x", "y"):
        starts = [int(r["start"]) for r in records if r["axis"] == axis]
        fixed = score(n, layout, axis, list(range(0, n+1, 2)))
        yield dict(nx=n, layout=layout, axis=axis, starts=" ".join(map(str, starts)),
                   **score(n, layout, axis, starts, limit), optimum=bound(gaps(n, layout, axis)),
                   fixed_hits=fixed["hits"], fixed_weight=fixed["weight"])


def fields(folder, n, layout, methods=METHODS):
    x, y = (np.r_[0., np.cumsum(gaps(n, layout, axis))] for axis in ("x", "y"))
    solution, exact = discrete_axes(x, y, layout in ("last", "right-two"))
    expected = np.stack([solution(32, True, lag)+1+.25*(32-lag)/2048 for lag in (0, 1)])
    predicted = float(np.abs(solution(32, True)-exact).max())
    raw = read(folder/"fields.csv")
    if len(raw) != len(methods)*(n+1)**2:
        raise ValueError("incomplete field archive")
    values, errors = {}, {}
    for method in methods:
        arr = np.array([[float(r[k]) for r in raw if r["method"] == method]
                        for k in ("current", "previous")]).reshape(expected.shape)
        errors[method] = float(np.max(np.abs(arr-expected)))
        if not errors[method] < 1e-9:
            raise ValueError(f"{layout} {method} discrete mismatch {errors[method]}")
        values[method] = arr
    return values, errors, predicted


def verify(raw, out, variable=False):
    timings, history, decisions, segments = [], [], [], []
    methods, cases = (VAR_METHODS, VAR_CASES) if variable else (METHODS, CASES)
    first = {}
    for n, name in cases:
        folder = raw/f"{n}-{name}"
        cpu = int((folder/"cpu.txt").read_text())
        decisions.extend(pairs(folder, n, name))
        if variable:
            segments.extend(pairs(folder, n, name, 3))
        values, errors, predicted = fields(folder, n, name, methods)
        if name in ("first", "left-two"):
            first[n] = values
        rotation = {m: float(np.abs(values[m][:, ::-1, ::-1]-first[n][m]).max())
                    if name in ("last", "right-two") else 0. for m in methods}
        for r in read(folder/"samples.csv"):
            if (int(r["nx"]), r["layout"]) != (n, name):
                raise ValueError("wrong data directory")
            timings.append(dict(**r, cpu=cpu, predicted=predicted, spectral_delta=errors[r["method"]],
                                rotation_delta=rotation[r["method"]]))
        history.extend(dict(nx=n, layout=name, **r) for r in read(folder/"history.csv"))
    summary = list(summarize(timings, history, decisions, segments if variable else None))
    out.mkdir(exist_ok=True, parents=True)
    for key, rows in (("samples", timings), ("history", history), ("pairs", decisions), ("summary", summary)):
        (out/(key+".csv")).write_text(table(rows))
    if variable:
        (out/"segments.csv").write_text(table(segments))
    replay(out, variable)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--var", action="store_true")
    args = parser.parse_args()
    verify(args.raw, args.out, args.var)
