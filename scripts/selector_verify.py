"""Verify exported current/previous fields before archiving the timed solves."""
import argparse
from pathlib import Path

import numpy as np

from accuracy_modes import discrete_axes
from selector_report import CASES, METHODS, expected, gaps, read, replay, summarize, table


def check_fields(folder, n, name, rx, ry, methods, choices):
    x, y = (np.r_[0., np.cumsum(gaps(n, name, ratio, axis))]
            for ratio, axis in ((rx, "x"), (ry, "y")))
    solve, exact = discrete_axes(x, y)
    predicted = float(np.max(np.abs(solve(32, True)-exact)))
    ref = np.stack([solve(32, True, lag)+1+.25*(32-lag)/2048 for lag in (0, 1)])
    rows = read(folder/"fields.csv")
    if len(rows) != len(methods)*(n+1)**2:
        raise ValueError("incomplete field archive")
    data, errors = {}, {}
    for m in methods:
        field = np.array([[float(r[k]) for r in rows if r["method"] == m]
                          for k in ("current", "previous")]).reshape(ref.shape)
        errors[m] = float(np.abs(field-ref).max())
        if not errors[m] < 1e-9:
            raise ValueError(f"{name} {m} discrete mismatch")
        data[m] = field
    for policy, chosen in choices.items():
        if not np.array_equal(data[policy], data[chosen]):
            raise ValueError("selected and fixed layers differ")
    return predicted, errors


def verify(raw, out):
    samples, history = [], []
    for n, name, ratio, _ in CASES:
        folder = raw/f"{n}-{name}"
        cpu = int((folder/"cpu.txt").read_text())
        chosen, _ = expected(n, name, ratio)
        predicted, errors = check_fields(folder, n, name, ratio, ratio, METHODS, {"adaptive": chosen})
        for r in read(folder/"samples.csv"):
            if (int(r["nx"]), r["layout"]) != (n, name):
                raise ValueError("wrong data directory")
            samples.append(dict(**r, cpu=cpu, predicted=predicted, spectral_delta=errors[r["method"]]))
        history.extend(dict(nx=n, layout=name, **r) for r in read(folder/"history.csv"))
    summary = list(summarize(samples, history))
    out.mkdir(exist_ok=True, parents=True)
    for key, rows in (("samples", samples), ("history", history), ("summary", summary)):
        (out/(key+".csv")).write_text(table(rows))
    replay(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    verify(args.raw, args.out)
