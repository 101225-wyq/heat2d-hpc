"""Replay pair and variable-tile timing designs and verify stored grid, pairing and heat data."""
import argparse
from collections import defaultdict
from math import fsum, isclose
from pathlib import Path
from statistics import median

from direction_report import read, stats, table
from pair_run import CASES, METHODS, VAR_CASES, VAR_METHODS

VAR_ORDER = tuple(tuple((i+j) % 10 for j in (0, 1, 9, 2, 8, 3, 7, 4, 6, 5)) for i in range(10))
FIRST = (0, 1, 8, 2, 7, 3, 6, 4, 5)
ORDER = tuple(tuple((i+j) % 9 for j in row) for row in (FIRST, FIRST[::-1]) for i in range(9))


def short_gaps(n, layout, axis):
    mid = n//2
    return {"uniform": (), "first": (0,), "last": (n-1,),
            "cross": (0 if axis == "x" else n-1,), "inner-even": (mid,), "inner-odd": (mid-1,),
            "ends": (0, n-1), "split": (3, n-4), "adjacent": (mid-1, mid),
            "left-two": (0, 1), "right-two": (n-2, n-1), "shifted": (mid, mid+1),
            "x-two": (mid-1, mid) if axis == "x" else (mid-1,),
            "y-two": (mid-1, mid) if axis == "y" else (mid-1,),
            "triple": (mid-1, mid, mid+1)}[layout]


def gaps(n, layout, axis):
    short = short_gaps(n, layout, axis)
    h = 1/(n*64)
    return [h if i in short else (1-len(short)*h)/(n-len(short)) for i in range(n)]


def groups(rows, cases=CASES):
    result = defaultdict(list)
    for r in rows:
        result[int(r["nx"]), r["layout"]].append(r)
    if set(result) != set(cases):
        raise ValueError("wrong layout matrix")
    return result


def score(n, layout, axis, starts, limit=2):
    ends = starts[1:]+[n+1]
    if not starts or starts[0] != 0 or not all(1 <= b-a <= limit for a, b in zip(starts, ends)):
        raise ValueError("invalid tile coverage")
    matched = set(range(1, n+1))-set(starts)
    edges = {i-1 for i in matched}
    weights = [1/h for h in gaps(n, layout, axis)]
    short = set(short_gaps(n, layout, axis))
    return dict(weight=fsum(weights[i] for i in edges), hits=len(edges & short), short=len(short))


def audit_pairs(n, layout, rows, limit=2):
    if sorted(r["axis"] for r in rows) != ["x", "y"]:
        raise ValueError("missing axis")
    for r in rows:
        starts = [int(i) for i in r["starts"].split()]
        fixed = score(n, layout, r["axis"], list(range(0, n+1, 2)))
        chosen = score(n, layout, r["axis"], starts, limit)
        if not isclose(chosen["weight"], float(r["optimum"]), rel_tol=1e-12):
            raise ValueError("lost conductance")
        for key, value in {**chosen, "fixed_weight": fixed["weight"], "fixed_hits": fixed["hits"]}.items():
            if not isclose(value, float(r[key]), rel_tol=1e-12):
                raise ValueError("inconsistent pair statistics")


def summarize(samples, history, pairs, segments=None):
    variable = segments is not None
    cases = VAR_CASES if variable else CASES
    design = (VAR_METHODS, VAR_ORDER) if variable else (METHODS, ORDER)
    data, steps, axes = (groups(rows, cases) for rows in (samples, history, pairs))
    if variable:
        chosen = groups(segments, cases)
    if len({int(r["cpu"]) for r in samples}) != 1 or int(samples[0]["cpu"]) < 0:
        raise ValueError("mixed CPU")
    for n, layout in cases:
        rows = data[n, layout]
        audit_pairs(n, layout, axes[n, layout])
        if variable:
            audit_pairs(n, layout, chosen[n, layout], 3)
        ratio = 1 if layout == "uniform" else 64
        if len(rows) != (200 if variable else 162) or any((int(r["ny"]), int(r["rx"]), int(r["ry"])) != (n, ratio, ratio)
                                   or not 0 <= float(r["rotation_delta"]) < 1e-9 for r in rows):
            raise ValueError("wrong grid, rounds or rotation")
        if layout not in ("last", "right-two") and any(float(r["rotation_delta"]) for r in rows):
            raise ValueError("unexpected rotation record")
        times = defaultdict(list)
        for r in rows:
            times[r["method"]].append(int(r["total_ns"]))
        fixed = times["block-xy"]
        for entry in stats(rows, steps[n, layout], dual=True, design=design):
            total = times[entry["method"]]
            result = dict(layout=layout, **entry, speedup_fixed=median(fixed)/median(total),
                          wins_fixed=sum(a < b for a, b in zip(total, fixed)))
            if variable:
                auto = times["block-auto"]
                result.update(speedup_auto=median(auto)/median(total),
                              wins_auto=sum(a < b for a, b in zip(total, auto)))
            yield result


def replay(data, variable=False):
    cases = VAR_CASES if variable else CASES
    keys = ["samples", "history", "pairs"]
    if variable:
        keys.append("segments")
    rows = [read(data/(key+".csv")) for key in keys]
    summary = list(summarize(*rows))
    if table(summary) != (data/"summary.csv").read_text():
        raise ValueError("summary differs from replay")
    print(len(cases), "cases,", len(rows[0]), "timings,", len(rows[1]), "audited steps")
    for key in ("error", "node", "region", "global", "cumulative", "residual", "field_delta",
                "transpose_delta", "spectral_delta", "rotation_delta"):
        print(key, max(float(r[key]) for r in rows[0]))
    errors = [[float(r["error"]) for r in group] for group in groups(rows[0], cases).values()]
    print("max error spread", max(max(v)-min(v) for v in errors))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--var", action="store_true")
    args = parser.parse_args()
    replay(args.data, args.var)
