"""Measure a frozen layout matrix. Run the separate verifier after timing."""
import argparse
import os
from pathlib import Path
import subprocess
import time

METHODS = ("none", "block-auto", "block-var", "line-xyx", "line-yxy", "adaptive")
ROUNDS = 18
# Each tuple is (intervals per axis, layout, compression, split).
CASES = ((24, "inner-odd", 64, "prior"), (24, "adjacent", 64, "prior"),
         (24, "triple", 64, "prior"), (28, "scattered", 64, "holdout"),
         (28, "off-pair", 64, "holdout"), (28, "x-chain", 64, "holdout"),
         (28, "y-chain", 64, "holdout"), (28, "two-pairs", 64, "holdout"),
         (28, "four-chain", 64, "holdout"), (28, "x-extra", 64, "holdout"),
         (28, "weak-pair", 4, "holdout"), (40, "off-pair", 32, "holdout"))


def run(exe, out, cpu):
    os.sched_setaffinity(0, {cpu})
    for n, name, ratio, _ in CASES:
        folder = out/f"{n}-{name}"
        folder.mkdir(parents=True, exist_ok=False)
        print(time.strftime("%H:%M:%S"), n, name, flush=True)
        args = [exe, "select-v1", name, *map(str, (n, n, ratio, ratio, 32, .003, 1e-13, ROUNDS)), folder]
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
