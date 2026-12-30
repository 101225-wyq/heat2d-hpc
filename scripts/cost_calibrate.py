"""Freeze sweep estimates from historical timings and pilot iteration counts."""
import argparse
from collections import defaultdict
from math import log, log2
from pathlib import Path
from statistics import median
import subprocess

from direction_report import read, table

ROOT = Path(__file__).resolve().parents[1]/"evidence"
PILOT = (("triple", 16, 8), ("triple", 32, 8), ("triple", 64, 8), ("triple", 64, 16),
         ("triple", 64, 32), ("x-chain", 16, 4), ("x-chain", 64, 4), ("x-chain", 16, 64),
         ("four-chain", 32, 8), ("x-extra", 32, 8))
X, Y = "line-xyx", "line-yxy"


def generate(exe, folder):
    for name, rx, ry in PILOT:
        path = folder/f"{name}-{rx}-{ry}.csv"
        with path.open("xb") as f:
            subprocess.run([exe, "tune", name, "28", "28", str(rx), str(ry), "32", ".003", "1e-13", "0"],
                           stdin=subprocess.DEVNULL, stdout=f, check=True)


def pilots(folder):
    for name, rx, ry in PILOT:
        rows = read(folder/f"{name}-{rx}-{ry}.csv")
        for r in rows:
            if r["method"] in (X, Y):
                yield {k: r[k] for k in ("layout", "nx", "ny", "rx", "ry", "method", "iterations",
                                          "steps", "rtol", "error", "residual", "node", "region",
                                          "global", "cumulative", "field_delta", "transpose_delta")}


def fit(pilot):
    costs = []
    paired, single, unequal = [], [], []
    if [(r["layout"], int(r["rx"]), int(r["ry"]), r["method"]) for r in pilot] != [
            (*case, m) for case in PILOT for m in (X, Y)]:
        raise ValueError("incomplete pilot")
    for path in ("selector/samples", "tune/pilot", "tune/samples", "tune/repeat", None):
        groups = defaultdict(lambda: defaultdict(list))
        for r in read(ROOT/(path+".csv")) if path else pilot:
            if r["method"] not in (X, Y):
                continue
            n = int(r["nx"])
            if not (n == int(r["ny"]) and (path or n == 28) and int(r["steps"]) == 32
                    and float(r["rtol"]) == 1e-13 and 0 < float(r["error"]) <= .003
                    and 0 <= float(r["residual"]) <= 1e-13 and int(r["iterations"]) > 0
                    and all(0 <= float(r[k]) < 1e-12 for k in ("node", "region", "global"))
                    and 0 <= float(r["cumulative"]) < 1e-11
                    and all(0 <= float(r[k]) < 1e-9 for k in ("field_delta", "transpose_delta"))):
                raise ValueError("invalid calibration case")
            groups[n, r["layout"], int(r["rx"]), int(r["ry"])][r["method"]].append(r)
        for (n, name, rx, ry), methods in groups.items():
            x, y = methods[X], methods[Y]
            if not x or len(x) != len(y) or any(len({r["iterations"] for r in a}) != 1 for a in (x, y)):
                raise ValueError("unpaired calibration data")
            if path:
                if any(not 0 < int(r["setup_ns"]) < int(r["total_ns"]) for r in x+y):
                    raise ValueError("invalid calibration timing")
                costs.append(tuple(median((int(r["total_ns"])-int(r["setup_ns"])) /
                                           (int(r["iterations"])*(n+1)**2) for r in a) for a in (x, y)))
            # Keep the old equal-ratio one-chain intercept independent of the new pilots.
            gain = log(int(y[0]["iterations"])/int(x[0]["iterations"]))
            if name in ("x-chain", "y-chain"):
                if rx == ry and rx >= 8:
                    single.append(gain if name == "x-chain" else -gain)
                elif not path:
                    unequal.append((log2(rx/ry), gain))
            elif name in ("triple", "four-chain") and rx != ry and path != "tune/repeat":
                paired.append(gain/log2(rx/ry))
    if tuple(map(len, (costs, paired, single, unequal))) != (45, 8, 7, 3):
        raise ValueError("unexpected calibration split")
    cx, cy = map(median, zip(*costs))
    intercept = median(single)
    slope = median((g-intercept)/contrast for contrast, g in unequal)
    return cx, cy, median(paired), intercept, slope


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pilot", type=Path, default=ROOT/"cost"/"pilot.csv")
    p.add_argument("--raw", type=Path)
    p.add_argument("--exe", type=Path)
    args = p.parse_args()
    if args.exe:
        if not args.raw:
            p.error("supply --raw with --exe")
        args.raw.mkdir(parents=True, exist_ok=True)
        generate(args.exe.resolve(), args.raw)
    if args.raw:
        args.pilot.write_text(table(list(pilots(args.raw))))
    print("ns per unknown (X, Y), two-chain slope, one-chain intercept and slope")
    print(*fit(read(args.pilot)))
