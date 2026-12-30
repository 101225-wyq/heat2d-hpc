"""Verify and replay the complete line-preconditioner experiment. Standard library only."""
import argparse
import csv
from collections import defaultdict
from math import ceil
from pathlib import Path
from statistics import median

from accuracy_report import SCHEDULE, table

METHODS = ("none", "jacobi", "line-x", "line-y")
DUAL_METHODS = METHODS + ("line-add", "line-xyx", "line-yxy", "block-xy")
DUAL_SCHEDULE = tuple(tuple((m+i) % 8 for m in (0, 1, 7, 2, 6, 3, 5, 4)) for i in range(8))
CASES = {(n, n, x, y) for n in (24, 48) for x, y in ((1, 1), (64, 1), (1, 64), (64, 64))}
CASES.update((24, 24, x, y) for r in (4, 16)
             for x, y in ((r, 1), (1, r), (r, r), (64, r), (r, 64)))
KEYS = ("nx", "ny", "rx", "ry")


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def by_case(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(int(row[k]) for k in KEYS)].append(row)
    if set(groups) != CASES:
        raise ValueError("incomplete grid design")
    return groups


def stats(samples, histories, dual=False, design=None, baseline="jacobi"):
    names, order = (DUAL_METHODS, DUAL_SCHEDULE) if dual else (METHODS, SCHEDULE)
    if design is not None:
        names, order = design
    count = len(names)
    methods = defaultdict(list)
    steps = defaultdict(list)
    n, extra = divmod(len(samples), count)
    if extra or n < 12 or n % len(order) or len(histories) != count*32:
        raise ValueError("incomplete block or history")
    for i, r in enumerate(samples):
        rnd, pos = divmod(i, count)
        method = names[order[rnd % len(order)][pos]]
        if (int(r["round"]), int(r["position"]), r["method"]) != (rnd+1, pos, method):
            raise ValueError("unbalanced timing order")
        if not (0 < int(r["setup_ns"]) < int(r["total_ns"])):
            raise ValueError("invalid times")
        invariant = {k: v for k, v in r.items() if k not in ("round", "position", "setup_ns", "total_ns")}
        if methods[method] and methods[method][0][0] != invariant:
            raise ValueError("inconsistent audited state")
        methods[method].append((invariant, int(r["setup_ns"]), int(r["total_ns"])))
    for r in histories:
        seq = steps[r["method"]]
        if r["method"] not in names or int(r["step"]) != len(seq)+1:
            raise ValueError("invalid step order")
        count, residual = int(r["iterations"]), float(r["residual"])
        if not (0 < count <= 2000 and 0 <= residual <= 1e-13):
            raise ValueError("invalid convergence record")
        seq.append((count, residual))
    reference = [t for _, _, t in methods[baseline]]
    ref = methods["none"][0][0]
    if dual:
        # Select one fixed line for this entire case, never the faster sample per round.
        lines = {m: [t for _, _, t in methods[m]] for m in ("line-x", "line-y")}
        best = min(lines, key=lambda m: median(lines[m]))
    for method in names:
        data = methods[method]
        r = data[0][0]
        if not (int(r["steps"]) == 32 and float(r["budget"]) == .003 and float(r["rtol"]) == 1e-13):
            raise ValueError("wrong duration or tolerance")
        if not (0 < float(r["error"]) <= .003 and r["predicted"] == ref["predicted"] and
                abs(float(r["error"])-float(r["predicted"])) < 1e-9 and
                abs(float(r["error"])-float(ref["error"])) < 1e-9 and
                all(0 <= float(r[k]) < 1e-12 for k in ("node", "region", "global")) and
                0 <= float(r["cumulative"]) < 1e-11 and
                all(0 <= float(r[k]) < 1e-9 for k in ("field_delta", "spectral_delta", "transpose_delta"))):
            raise ValueError("accuracy, energy or transpose mismatch")
        if len(steps[method]) != 32:
            raise ValueError("incomplete step history")
        counts, residuals = zip(*steps[method])
        iterations = sum(counts)
        if (iterations != int(r["iterations"]) or max(counts) != int(r["max_iter"]) or
                max(residuals) != float(r["residual"])):
            raise ValueError("iteration or true residual mismatch")
        advance = median(t-s for _, s, t in data)
        totals = [t for _, _, t in data]
        total = median(totals)
        result = dict(**{k: r[k] for k in KEYS}, method=method, steps=32, error=r["error"],
                   iterations=iterations, it_per_step=iterations/32, first_iter=counts[0],
                   last_iter=counts[-1], max_iter=max(counts), residual=max(residuals), rounds=n,
                   setup_ms=median(s for _, s, _ in data)/1e6, advance_ms=advance/1e6,
                   advance_us_per_iter=advance/iterations/1e3, total_ms=total/1e6,
                   p90_ms=sorted(totals)[ceil(.9*n)-1]/1e6, speedup=median(reference)/total,
                   wins=sum(a < b for a, b in zip(totals, reference)))
        if dual:
            result.update(best_line=best, speedup_line=median(lines[best])/total,
                          wins_line=sum(a < b for a, b in zip(totals, lines[best])))
        yield result


def summarize(rows, steps, dual=False):
    timings, histories = by_case(rows), by_case(steps)
    if len({int(r["cpu"]) for r in rows}) != 1 or len({len(group) for group in timings.values()}) != 1:
        raise ValueError("inconsistent CPU or batch sizes")
    return [r for key in sorted(CASES) for r in stats(timings[key], histories[key], dual)]


def combine(raw, out, dual=False):
    samples, history = [], []
    for folder in sorted(raw.iterdir()):
        if folder.is_dir():
            group = read(folder/"samples.csv")
            samples.extend(group)
            for step in read(folder/"history.csv"):
                history.append({**{k: group[0][k] for k in KEYS}, **step})
    summary = summarize(samples, history, dual)
    out.mkdir(exist_ok=True, parents=True)
    for name, rows in (("samples", samples), ("history", history), ("summary", summary)):
        (out/(name+".csv")).write_text(table(rows))
    print(len(CASES), "cases,", len(samples), "timings,", len(history), "audited steps")
    for key in ("error", "node", "region", "global", "cumulative", "residual", "field_delta",
                "transpose_delta", "spectral_delta"):
        print(key, max(float(r[key]) for r in samples))
    spread = []
    for rows in by_case(samples).values():
        errors = [float(r["error"]) for r in rows]
        spread.append(max(errors)-min(errors))
    print("max error spread", max(spread))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--dual", action="store_true")
    args = parser.parse_args()
    combine(args.raw, args.out, args.dual)
