"""Paired comparison of the frozen V1 rule and tuned adaptive PCG."""
import argparse
import os
from pathlib import Path
import subprocess
import time

METHODS = ("none", "block-auto", "block-var", "line-xyx", "line-yxy", "adaptive-v1", "adaptive")
# intervals per axis, layout, x and y compression, split, rounds
CASES = ((28, "weak-pair", 4, 4, "prior", 28),
         (28, "x-extra", 64, 64, "prior", 28),
         (28, "shifted", 4, 4, "holdout", 14),
         (28, "x-two", 4, 4, "holdout", 14),
         (28, "y-two", 4, 4, "holdout", 14),
         (28, "two-pairs", 4, 4, "holdout", 14),
         (28, "scattered", 4, 4, "holdout", 14),
         (32, "off-pair", 2, 2, "holdout", 14),
         (32, "off-pair", 3, 3, "holdout", 14),
         (32, "off-pair", 4, 4, "holdout", 14),
         (32, "off-pair", 6, 6, "holdout", 14),
         (32, "off-pair", 8, 8, "holdout", 14),
         (28, "y-extra", 32, 32, "holdout", 14),
         (32, "x-extra", 16, 16, "holdout", 14),
         (28, "triple", 32, 16, "holdout", 14),
         (28, "triple", 16, 32, "holdout", 14),
         (32, "x-chain", 64, 64, "holdout", 14),
         (32, "y-chain", 64, 64, "holdout", 14))


def run(exe, out, cpu):
    os.sched_setaffinity(0, {cpu})
    for n, name, rx, ry, _, rounds in CASES:
        folder = out/f"{n}-{name}-{rx}-{ry}"
        folder.mkdir(parents=True, exist_ok=False)
        print(time.strftime("%H:%M:%S"), n, name, rx, ry, rounds, flush=True)
        args = [exe, "tune", name, *map(str, (n, n, rx, ry, 32, .003, 1e-13, rounds)), folder]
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
