"""Prospective geometry matrix. The two historical failures are reported separately."""
import argparse
from pathlib import Path

from cost_run import run as benchmark

METHODS = ("none", "line-xyx", "line-yxy", "sweep-cost", "sweep-geometry")
# intervals, gap layout, x and y compression, split, rounds
CASES = ((28, "offset-chain", 16, 8, "prior", 20),
         (32, "four-chain", 24, 16, "prior", 20),
         (28, "offset-chain", 18, 9, "holdout", 20),
         (28, "run-7-18-4", 18, 9, "holdout", 20),
         (28, "run-13-13-3", 18, 9, "holdout", 20),
         (28, "run-0-0-3", 18, 9, "holdout", 20),
         (30, "run-8-19-3", 17, 9, "holdout", 20),
         (30, "run-8-19-4", 17, 9, "holdout", 20),
         (32, "run-8-8-3", 26, 16, "holdout", 20),
         (32, "four-chain", 26, 16, "holdout", 20),
         (32, "run-8-8-5", 26, 16, "holdout", 20),
         (32, "run-15-15-4", 26, 16, "holdout", 20),
         (32, "run-9-9-4", 16, 26, "holdout", 20),
         (34, "run-8-8-4", 24, 16, "holdout", 20),
         (36, "run-8-10-4", 16, 8, "holdout", 20),
         (28, "x-chain", 12, 24, "holdout", 20))


def run(exe, out, cpu, cases=CASES):
    benchmark(exe, out, cpu, cases, mode="geometry")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cpu", type=int, required=True)
    args = parser.parse_args()
    run(args.exe.resolve(), args.out, args.cpu)
