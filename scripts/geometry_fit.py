"""Audit matched interval movements, then freeze conservative local log gains."""
import argparse
from collections import defaultdict
from math import log
from pathlib import Path
from statistics import median

from direction_report import read, table
from geometry_probe import design

TRAINING = Path(__file__).resolve().parents[1]/"evidence"/"geometry"/"probe.csv"
KNOTS = ((16, 8), (24, 16), (32, 16))


def controls(rows):
    if len(rows) != 2*len(list(design())):
        raise ValueError("incomplete geometry controls")
    for (n, layout, rx, ry), x, y in zip(design(), rows[::2], rows[1::2]):
        for r, method in ((x, "line-xyx"), (y, "line-yxy")):
            if (int(r["nx"]), int(r["ny"]), r["layout"], int(r["rx"]), int(r["ry"]),
                    r["method"]) != (n, n, layout, rx, ry, method):
                raise ValueError("unexpected geometry or method in controls")
            if not (int(r["steps"]) == 32 and float(r["rtol"]) == 1e-13 and
                    0 < int(r["max_iter"]) <= 2000 and
                    int(r["max_iter"]) <= int(r["iterations"]) <= 32*int(r["max_iter"]) and
                    0 <= float(r["residual"]) <= 1e-13 and 0 < float(r["error"]) <= .003 and
                    all(0 <= float(r[k]) < 1e-12 for k in ("node", "region", "global")) and
                    0 <= float(r["cumulative"]) < 1e-11 and
                    all(0 <= float(r[k]) < 1e-9 for k in ("field_delta", "transpose_delta"))):
                raise ValueError("failed calibration audit")
        i, j, k = map(int, layout.split("-")[1:])
        # Only the four single-gap perturbations fit the model. The two
        # original failures are among the other locations, never fit here.
        use = abs(i-n//4)+abs(j-n//4) == 1
        ix, iy = int(x["iterations"]), int(y["iterations"])
        yield dict(n=n, rx=rx, ry=ry, sx=i, sy=j, length=k, fit=int(use),
                   xyx=ix, yxy=iy, saved_pct=100*(1-ix/iy), log_gain=log(iy/ix))


def fit(records):
    by_key = defaultdict(list)
    for r in records:
        if r["fit"]:
            by_key[r["length"], r["n"], r["rx"], r["ry"]].append(r["log_gain"])
    if len(by_key) != 18 or any(len(values) != 4 for values in by_key.values()):
        raise ValueError("each anchor needs four distinct neighbouring positions")
    return {key: round(sorted(values)[1], 4) for key, values in by_key.items()}


def report(data, out=None):
    records = list(controls(read(data)))
    model = fit(records)
    if out is not None:
        out.write_text(table(records))
    print("controls", len(records), "fit cases", sum(r["fit"] for r in records))
    for length in (3, 4):
        for n in (28, 32, 36):
            print("length", length, "intervals", n, "log gain", *(model[(length, n, *xy)] for xy in KNOTS))
    pairs = list(zip(records[::2], records[1::2]))
    for k in ("xyx", "yxy", "saved_pct"):
        changes = [b[k]-a[k] for a, b in pairs]
        print("4 minus 3", k, "min/median/max", min(changes), median(changes), max(changes),
              "positive/equal/negative", sum(v > 0 for v in changes), changes.count(0), sum(v < 0 for v in changes))
    for k in ("xyx", "yxy", "saved_pct"):
        groups = defaultdict(list)
        for r in records:
            groups[r["n"], r["rx"], r["ry"], r["length"]].append(r[k])
        spread = [max(v)-min(v) for v in groups.values()]
        print("range across positions", k, "min/median/max", min(spread), median(spread), max(spread))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--probe", type=Path, default=TRAINING)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    report(args.probe, args.out)
