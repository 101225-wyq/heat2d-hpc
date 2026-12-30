"""Rebuild adaptive decisions, numerical gates and paired costs without NumPy."""
import argparse
from collections import defaultdict
from itertools import groupby
from math import ceil
from pathlib import Path
from statistics import median

from direction_report import read, stats, table
from selector_run import CASES, METHODS, ROUNDS

ORDER = tuple(tuple((j+i) % 6 for j in (0, 1, 5, 2, 4, 3)) for i in range(6))
FIXED = METHODS[1:-1]


def indices(n, layout, axis):
    mid, a, b = n//2, n//4, n-1-n//4
    def chain(i, length):
        return tuple(range(i, i+length))
    if layout.startswith("run-"):
        sx, sy, length = map(int, layout.split("-")[1:])
        start = sx if axis == "x" else sy
        if not (1 <= length < n and 0 <= start <= n-length):
            raise ValueError("chain outside grid")
        return chain(start, length)
    if layout == "inner-odd":
        return (mid-1,)
    if layout in ("adjacent", "triple"):
        return chain(mid-1, 2 if layout == "adjacent" else 3)
    if layout == "shifted":
        return chain(mid, 2)
    if layout in ("x-two", "y-two"):
        return chain(mid-1, 2 if axis == layout[0] else 1)
    if layout == "scattered":
        return (a, b)
    if layout in ("off-pair", "weak-pair"):
        return chain(a if axis == "x" else b-1, 2)
    if layout in ("x-chain", "y-chain"):
        return chain(a, 3) if layout[0] == axis else (a, b)
    if layout == "two-pairs":
        return chain(a, 2)+chain(b-1, 2)
    if layout == "edge-chain":
        return chain(0, 3)
    if layout == "offset-chain":
        return chain(a if axis == "x" else b-2, 3)
    if layout == "four-chain":
        return chain(a, 4)
    if layout in ("x-extra", "y-extra"):
        return chain(a, 3)+((b,) if axis == layout[0] else ())
    raise ValueError(layout)


def gaps(n, layout, ratio, axis):
    short = indices(n, layout, axis)
    h = 1/(n*ratio)
    return [h if i in short else (1-len(short)*h)/(n-len(short)) for i in range(n)]


def expected(n, layout, ratio):
    def profile(axis):
        weights = [1/h for h in gaps(n, layout, ratio, axis)]
        threshold = 8*sorted(weights)[(n-1)//2]
        strong = [w >= threshold for w in weights]
        longest = max((len(list(g)) for on, g in groupby(strong) if on), default=0)
        return longest, sum(strong)
    x, y = profile("x"), profile("y")
    if max(x[0], y[0]) >= 3:
        chosen = "line-xyx" if x > y else "line-yxy"
    elif max(x[0], y[0]) == 2:
        chosen = "block-var"
    else:
        chosen = "block-auto"
    return chosen, (x[1], y[1], x[0], y[0])


def group(rows):
    result = defaultdict(list)
    for r in rows:
        result[int(r["nx"]), r["layout"]].append(r)
    if set(result) != {(n, name) for n, name, _, _ in CASES}:
        raise ValueError("incomplete selector cases")
    return result


def summarize(samples, history):
    groups, steps = group(samples), group(history)
    cpus = {int(r["cpu"]) for r in samples}
    if len(cpus) != 1 or min(cpus) < 0:
        raise ValueError("invalid CPU set")
    for n, name, ratio, split in CASES:
        rows, hist = groups[n, name], steps[n, name]
        choice, profile = expected(n, name, ratio)
        if len(rows) != ROUNDS*len(METHODS):
            raise ValueError("missing timing round")
        times, picks, decisions = defaultdict(list), defaultdict(list), defaultdict(list)
        checks = []
        for r in rows:
            if (int(r["ny"]), int(r["rx"]), int(r["ry"])) != (n, ratio, ratio):
                raise ValueError("unexpected grid")
            m = r["method"]
            pick, decision = int(r["selection_ns"]), int(r["decision_ns"])
            metrics = tuple(int(r[k]) for k in ("strong_x", "strong_y", "run_x", "run_y"))
            if m == "adaptive":
                if (r["chosen"] != choice or metrics != profile or
                        not 0 < decision <= pick < int(r["setup_ns"])):
                    raise ValueError("incorrect selector profile or timing")
            elif r["chosen"] != m or any(metrics) or pick or decision:
                raise ValueError("manual method ran selector")
            times[m].append(int(r["total_ns"]))
            picks[m].append(pick)
            decisions[m].append(decision)
            checks.append({k: v for k, v in r.items() if k not in ("selection_ns", "decision_ns")})
        results = list(stats(checks, hist, design=(METHODS, ORDER), baseline="block-auto"))
        def path(method):
            return [(r["iterations"], r["residual"]) for r in hist if r["method"] == method]
        if path(choice) != path("adaptive"):
            raise ValueError("selected and fixed histories differ")
        first = {r["method"]: r for r in rows}
        for key in ("error", "spectral_delta", "field_delta", "node", "region", "global", "cumulative"):
            if first[choice][key] != first["adaptive"][key]:
                raise ValueError("selected and fixed fields or heat differ")
        best = min(FIXED, key=lambda k: median(times[k]))
        for entry in results:
            m = entry["method"]
            ref = first[m]
            selected = ref["chosen"]
            total = median(times[m])
            delta = [a-b for a, b in zip(times[m], times[selected])]
            yield dict(split=split, layout=name, **entry, chosen=selected,
                       **{k: ref[k] for k in ("strong_x", "strong_y", "run_x", "run_y")},
                       selection_us=median(picks[m])/1e3, decision_us=median(decisions[m])/1e3,
                       selection_p90_us=sorted(picks[m])[ceil(.9*ROUNDS)-1]/1e3,
                       selection_pct=100*median(picks[m])/total,
                       paired_delta_ms=median(delta)/1e6,
                       best_fixed=best, gap_pct=100*(total/median(times[best])-1))


def replay(data):
    samples, history = (read(data/(key+".csv")) for key in ("samples", "history"))
    summary = list(summarize(samples, history))
    if table(summary) != (data/"summary.csv").read_text():
        raise ValueError("summary differs from replay")
    print(len(CASES), "cases,", len(samples), "timings,", len(history), "audited steps")
    for key in ("error", "node", "region", "global", "cumulative", "residual",
                "field_delta", "transpose_delta", "spectral_delta"):
        print(key, max(float(r[key]) for r in samples))
    errors = [[float(r["error"]) for r in rows] for rows in group(samples).values()]
    print("max error spread", max(max(e)-min(e) for e in errors))
    for split in ("prior", "holdout"):
        rows = [r for r in summary if r["method"] == "adaptive" and r["split"] == split]
        print(split, sum(r["chosen"] == r["best_fixed"] for r in rows), "of", len(rows),
              "best picks, median gap (%)", median(r["gap_pct"] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    replay(parser.parse_args().data)
