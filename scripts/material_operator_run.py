"""Counterbalanced assembly reuse experiment. Start each arm in a separate MPI job."""
import argparse
from pathlib import Path
from random import Random

from material_wall_run import HEADERS as WALL_HEADERS, LAYOUTS, SIZES, run

ARMS = ("four-reuse", "four-operator", "sixteen-reuse", "sixteen-operator")
HEADERS = dict(WALL_HEADERS, calls=WALL_HEADERS["calls"]+["build", "compare"])


def segments(name):
    return 4 if name.startswith("four-") else 16


def schedule():
    # Four arms, three Williams squares. Rotate binding independently of
    # execution position. Each arm appears on each rank mapping three times.
    rng = Random(133)
    for batch in range(3):
        arms = list(ARMS)
        rng.shuffle(arms)
        for row in range(4):
            block = batch*4 + row + 1
            sizes = SIZES if block % 2 else SIZES[::-1]
            i = (block-1) % 3
            layouts = LAYOUTS if (block-1)//2 % 2 else LAYOUTS[::-1]
            cases = [(n, m) for n in sizes[i:]+sizes[:i] for m in layouts]
            for slot, col in enumerate((0, 1, 3, 2), 1):
                yield block, slot, arms[(row+col) % 4], (row+batch) % 4, cases


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cpus", type=int, nargs=4, default=[8, 10, 12, 14])
    args = parser.parse_args()
    run(args.build, args.out, args.cpus, plan=schedule, headers=HEADERS, segments=segments,
        prefix="fixed-", design="Three balanced squares, seed 133")
