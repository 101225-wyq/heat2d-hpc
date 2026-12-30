"""Rebuild comparable, position-balanced accuracy timings using only the standard library."""
import argparse
import csv
import io
from collections import defaultdict
from math import ceil, isfinite
from pathlib import Path
from statistics import median

METHODS = ("explicit", "none", "jacobi", "line-x")
SCHEDULE = ((0, 1, 3, 2), (1, 2, 0, 3), (2, 3, 1, 0), (3, 0, 2, 1))
SCENARIOS = {(suite, 24, 16, r) for suite in ("loose", "tight") for r in (1, 4, 8, 12, 16, 24, 32, 64)}
SCENARIOS.update(("matched", 24, 16, r) for r in (32, 48, 56, 60, 64, 128))
SCENARIOS.update(("tight", 48, 32, r) for r in (1, 8, 16, 32))


def table(rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


def stats(group):
    first = group[0]
    by_method = defaultdict(list)
    n, rem = divmod(len(group), 4)
    if rem or n < 12 or n % 4:
        raise ValueError("need complete four-round blocks")
    for i, row in enumerate(group):
        rnd, pos = divmod(i, 4)
        method = METHODS[SCHEDULE[rnd % 4][pos]]
        if (int(row["round"]), int(row["position"]), row["method"]) != (rnd+1, pos, method):
            raise ValueError("unbalanced or reordered timing")
        if not 0 < int(row["setup_ns"]) < int(row["total_ns"]):
            raise ValueError("invalid setup or total")
        data = {k: v for k, v in row.items() if k not in ("round", "position", "total_ns", "setup_ns")}
        if by_method[method] and data != by_method[method][0][0]:
            raise ValueError("audit or solver changed within a group")
        by_method[method].append((data, int(row["setup_ns"]), int(row["total_ns"])))

    suite = first["suite"]
    nx, ny, ratio = (int(first[k]) for k in ("nx", "ny", "ratio"))
    fe = by_method["explicit"]
    fe_error = float(fe[0][0]["error"])
    fe_times = [s[2] for s in fe]
    baseline = median(fe_times)
    budget = float(first["budget"])
    if not (0 < budget < 1 and
            (suite == "matched" or budget == {"loose": .01, "tight": .003}[suite])):
        raise ValueError("inconsistent temperature budget")
    for method in METHODS:
        rows = by_method[method]
        data = rows[0][0]
        if any(data[k] != first[k] for k in
               ("suite", "nx", "ny", "ratio", "budget", "rtol", "limit", "cpu", "pc_delta")):
            raise ValueError("different experiment parameters")
        if any(not isfinite(float(v)) for k, v in data.items() if k not in ("suite", "method") and v):
            raise ValueError("non-finite data")
        err, limit, tol = (float(data[k]) for k in ("error", "limit", "rtol"))
        steps, it, peak = (int(data[k]) for k in ("steps", "iterations", "max_iter"))
        if not (0 < err <= budget and abs(err-float(data["predicted"])) < 1e-9 and
                tol == 1e-13 and 0 <= float(data["residual"]) <= tol and
                all(0 <= float(data[k]) < 1e-12 for k in ("node", "region", "global")) and
                0 <= float(data["cumulative"]) < 1e-11 and 0 <= float(data["pc_delta"]) < 1e-9):
            raise ValueError("failed numerical check")
        if suite == "matched" and abs(err/fe_error-1) > .05:
            raise ValueError("errors not matched")
        if method == "explicit":
            if not (it == peak == 0 and steps >= 2 and 1/64/steps <= limit < 1/64/(steps-1)):
                raise ValueError("incorrect explicit step count")
        elif not (steps > 1 and peak <= it <= peak*steps and 0 < peak <= 2000 and
                  float(data["previous"]) > budget and steps == int(by_method["none"][0][0]["steps"])):
            raise ValueError("invalid implicit step count or iterations")
        totals = [t for _, _, t in rows]
        advance = median(t-s for _, s, t in rows)
        total = median(totals)
        yield dict(suite=suite, nx=nx, ny=ny, ratio=ratio, budget=budget, method=method,
                   steps=steps, error=err, iterations=it, it_per_step=it/steps, max_iter=peak,
                   rounds=n, setup_ms=median(s for _, s, _ in rows)/1e6,
                   advance_ms=advance/1e6, advance_us_per_iter=advance/it/1e3 if it else "",
                   total_ms=total/1e6, p90_ms=sorted(totals)[ceil(n*.9)-1]/1e6,
                   speedup=baseline/total, wins=sum(t < ref for t, ref in zip(totals, fe_times)))


def summarize(rows):
    groups = defaultdict(list)
    for row in rows:
        key = (row["suite"], *(int(row[k]) for k in ("nx", "ny", "ratio")))
        groups[key].append(row)
    if (set(groups) != SCENARIOS or len({r["cpu"] for r in rows}) != 1 or
            len({len(g) for g in groups.values()}) != 1):
        raise ValueError("wrong scenario coverage, CPU or sample count")
    return [record for key in sorted(groups) for record in stats(groups[key])]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    for path in sorted(args.raw.glob("*.csv")):
        with path.open(newline="") as f:
            rows.extend(csv.DictReader(f))
    summary = summarize(rows)
    args.out.mkdir(exist_ok=True, parents=True)
    (args.out/"samples.csv").write_text(table(rows))
    (args.out/"summary.csv").write_text(table(summary))
    print("verified", len(rows), "timings in", len(summary)//4, "scenarios")
    for k in ("node", "region", "global", "cumulative", "pc_delta", "residual"):
        print(k, max(float(r[k]) for r in rows))
    print("spectral mismatch", max(abs(float(r["error"])-float(r["predicted"])) for r in rows))


if __name__ == "__main__":
    main()
