"""Paired comparison of adaptive and sweep-cost with fixed XYX and YXY."""
import argparse
import os
from pathlib import Path
import subprocess
import time

METHODS = ("none", "line-xyx", "line-yxy", "adaptive", "sweep-cost")
# Intervals per axis, layout, x and y compression, split, rounds.
CASES = ((28, "triple", 32, 16, "prior", 20),
         (28, "x-extra", 64, 64, "prior", 20),
         (32, "x-extra", 16, 16, "prior", 20),
         (28, "triple", 24, 16, "holdout", 20),
         (28, "triple", 48, 24, "holdout", 20),
         (28, "triple", 48, 12, "holdout", 20),
         (28, "triple", 12, 48, "holdout", 20),
         (32, "edge-chain", 32, 16, "holdout", 20),
         (32, "edge-chain", 48, 8, "holdout", 20),
         (28, "offset-chain", 16, 8, "holdout", 20),
         (28, "offset-chain", 32, 8, "holdout", 20),
         (32, "four-chain", 24, 16, "holdout", 20),
         (28, "x-chain", 8, 32, "holdout", 20),
         (28, "y-chain", 32, 8, "holdout", 20),
         (28, "x-chain", 32, 4, "holdout", 20),
         (28, "x-chain", 24, 24, "holdout", 20),
         (28, "y-extra", 24, 16, "holdout", 20))


def run(exe, out, cpu, cases=CASES, mode="cost"):
    os.sched_setaffinity(0, {cpu})
    for n, name, rx, ry, _, rounds in cases:
        folder = out/f"{n}-{name}-{rx}-{ry}"
        folder.mkdir(parents=True, exist_ok=False)
        print(time.strftime("%H:%M:%S"), n, name, rx, ry, rounds, flush=True)
        args = [exe, mode, name, *map(str, (n, n, rx, ry, 32, .003, 1e-13, rounds)), folder]
        result = subprocess.run(args, stdout=subprocess.PIPE, stdin=subprocess.DEVNULL,
                                timeout=900, check=True)
        (folder/"cpu.txt").write_text(str(cpu)+"\n")
        (folder/"samples.csv").write_bytes(result.stdout)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cpu", type=int, required=True)
    args = parser.parse_args()
    run(args.exe.resolve(), args.out, args.cpu)
