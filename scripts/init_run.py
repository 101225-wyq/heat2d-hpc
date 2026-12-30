"""Compare three initializers at a fixed six-case batch size."""
import argparse
from itertools import permutations
from pathlib import Path
from random import Random

from batch_run import capture

MODES = ("scatter", "local", "factor")


def schedule():
    rng = Random(55)
    orders = list(permutations(MODES))
    for cycle in range(4):
        for pos, order in enumerate(rng.sample(orders, len(orders)), 1):
            for slot, mode in enumerate(order, 1):
                yield cycle*len(orders)+pos, slot, mode


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--power", required=True)
    args = parser.parse_args()
    capture(args.build, args.directory, args.power, init_plan=schedule())
