"""Collect paired fixed, V2, uniform cap and working-set budget measurements."""
import argparse
from pathlib import Path

from selection_run import collect, ordered_jobs

MODES = ("combined", "v2", "steps", "adaptive")
# Old fallback, active short solves, common step count, boundaries and tails.
JOBS = [
    (640, 640, 48, 4, 2), (2048, 2048, 48, 4, 2),
    (321, 257, 64, 4, 2), (2048, 2048, 96, 4, 2), (1571, 1453, 96, 4, 2),
    (1024, 1024, 119, 4, 2), (1024, 1024, 120, 4, 2),
    (384, 321, 128, 4, 2), (1024, 1024, 128, 4, 2), (1537, 1441, 128, 4, 2),
    (1017, 713, 128, 2, 4), (577, 449, 191, 3, 2), (577, 449, 192, 3, 2),
    (577, 449, 607, 4, 2), (385, 263, 703, 4, 2), (385, 263, 704, 4, 2),
]


def schedule():
    return ordered_jobs(JOBS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--power", default="unrecorded")
    args = parser.parse_args()
    collect(args.build, args.output, args.power, schedule, "budget-")
