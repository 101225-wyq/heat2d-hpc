"""Replay the two selectors from grid geometry and the archived numerical audit."""
import argparse
from collections import defaultdict
from itertools import groupby
from math import ceil
from pathlib import Path
from statistics import median

from direction_report import read, stats, table
from selector_report import gaps
from tune_run import CASES, METHODS

FIRST = (0, 1, 6, 2, 5, 3, 4)
ORDER = tuple(tuple((k+i) % 7 for k in row) for row in (FIRST, FIRST[::-1]) for i in range(7))
OLD, NEW = METHODS[-2:]
FEATURES = ("strong_x", "strong_y", "run_x", "run_y", "sweep_x", "sweep_y")


def profile(widths, legacy):
    # The homogeneous unit square has total conductance 1/h on each cut.
    w = [1/h for h in widths]
    base = sorted(w)[(len(w)-1)//2]
    normalized = [x/base for x in w]
    def runs(limit):
        return [len(list(g)) for on, g in groupby(normalized, lambda x: x >= limit) if on]
    blocks = runs(8 if legacy else 2)
    lines = runs(8)
    bottleneck = max(min(group) for group in zip(normalized, normalized[1:], normalized[2:]))
    return sum(blocks), max(blocks, default=0), max(lines, default=0), bottleneck


def expected(n, name, rx, ry, policy):
    legacy = policy == OLD
    x = profile(gaps(n, name, rx, "x"), legacy)
    y = profile(gaps(n, name, ry, "y"), legacy)
    if max(x[2], y[2]) >= 3:
        if x[2] != y[2]:
            first_x = x[2] > y[2]
        else:
            first_x = x[0] > y[0] if legacy else 8*x[3] > 9*y[3]
        chosen = "line-xyx" if first_x else "line-yxy"
    else:
        chosen = "block-var" if max(x[1], y[1]) == 2 else "block-auto"
    return chosen, (x[0], y[0], x[1], y[1], x[2], y[2])


def group(rows, cases=CASES):
    groups = defaultdict(list)
    for r in rows:
        groups[int(r["nx"]), r["layout"], int(r["rx"]), int(r["ry"])].append(r)
    if set(groups) != {case[:4] for case in cases}:
        raise ValueError("incomplete or unexpected grid matrix")
    return groups


def compare(samples, history, cases, methods, order, predict):
    """Run the shared gates for a reference, fixed actions and two policies."""
    baseline, candidate = methods[-2:]
    groups, steps = group(samples, cases), group(history, cases)
    cpus = {int(r["cpu"]) for r in samples}
    if len(cpus) != 1 or min(cpus) < 0:
        raise ValueError("invalid CPU set")
    for n, name, rx, ry, split, rounds in cases:
        key = n, name, rx, ry
        rows, hist = groups[key], steps[key]
        choices = {m: predict(*key, m) for m in (baseline, candidate)}
        if len(rows) != rounds*len(methods):
            raise ValueError("missing timing round")
        times, picks, decisions = defaultdict(list), defaultdict(list), defaultdict(list)
        checks = []
        for r in rows:
            m = r["method"]
            select, decide = int(r["selection_ns"]), int(r["decision_ns"])
            if int(r["ny"]) != n:
                raise ValueError("grid mismatch")
            features = tuple(int(r[k]) for k in FEATURES)
            if m in choices:
                if ((r["chosen"], features) != choices[m] or
                        not 0 < decide <= select < int(r["setup_ns"])):
                    raise ValueError("incorrect selector profile or costs")
            elif r["chosen"] != m or any(features) or select or decide:
                raise ValueError("fixed solver ran selector")
            times[m].append(int(r["total_ns"]))
            picks[m].append(select)
            decisions[m].append(decide)
            checks.append({k: v for k, v in r.items() if k not in ("selection_ns", "decision_ns")})
        results = list(stats(checks, hist, design=(methods, order), baseline=baseline))
        first = {r["method"]: r for r in rows}
        paths = {m: [(r["iterations"], r["residual"]) for r in hist if r["method"] == m]
                 for m in methods}
        for policy, (choice, _) in choices.items():
            if paths[policy] != paths[choice]:
                raise ValueError("selected and fixed histories differ")
            for k in ("error", "spectral_delta", "field_delta", "node", "region", "global", "cumulative"):
                if first[policy][k] != first[choice][k]:
                    raise ValueError("selected and fixed field or heat mismatch")
        best = min(methods[1:-2], key=lambda k: median(times[k]))
        for entry in results:
            m = entry["method"]
            ref = first[m]
            total = median(times[m])
            delta = [a-b for a, b in zip(times[m], times[baseline])]
            yield dict(split=split, layout=name, **entry, chosen=ref["chosen"],
                       **{k: ref[k] for k in FEATURES},
                       selection_us=median(picks[m])/1e3, decision_us=median(decisions[m])/1e3,
                       selection_p90_us=sorted(picks[m])[ceil(.9*rounds)-1]/1e3,
                       selection_pct=100*median(picks[m])/total,
                       paired_delta_ms=median(delta)/1e6,
                       best_fixed=best, gap_pct=100*(total/median(times[best])-1))


def summarize(samples, history):
    return compare(samples, history, CASES, METHODS, ORDER, expected)


def replay(data):
    samples, hist = (read(data/(k+".csv")) for k in ("samples", "history"))
    summary = list(summarize(samples, hist))
    if table(summary) != (data/"summary.csv").read_text():
        raise ValueError("summary differs from replay")
    print(len(CASES), "cases,", len(samples), "timings,", len(hist), "audited steps")
    for key in ("error", "node", "region", "global", "cumulative", "residual",
                "field_delta", "transpose_delta", "spectral_delta"):
        print(key, max(float(r[key]) for r in samples))
    errors = [[float(r["error"]) for r in rows] for rows in group(samples).values()]
    print("max error spread", max(max(e)-min(e) for e in errors))
    for split in ("prior", "holdout", "4x", "all"):
        for m in (OLD, NEW):
            rows = [r for r in summary if r["method"] == m and
                    (split in ("all", r["split"]) or split == "4x" and int(r["rx"]) == int(r["ry"]) == 4)]
            print(split, m, sum(r["chosen"] == r["best_fixed"] for r in rows), "of", len(rows),
                  "best picks, sum iterations", sum(r["iterations"] for r in rows),
                  "sum medians (ms)", sum(r["total_ms"] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    replay(parser.parse_args().data)
