"""Paired six-way progress trial, with a second balanced schedule."""
import argparse
from pathlib import Path

from mixed_hybrid_run import prepare
from mixed_overlap_run import collect
from mixed_progress_run import CASES, WORKERS

MODES = ("blocking", "overlap", "poll", "limited", "recv", "some")
BLOCKS = 36
INTERVAL = {256: 16, 1024: 1}


def key(n, mode):
    return mode if mode in MODES[:2] else f"{mode}:{INTERVAL[n]}"


def plan(repeat=False, small=False):
    if small and repeat:
        raise ValueError("the small-only schedule is separate from the repeat")
    if small:
        # No large-grid cases. For a given mode order, both layouts get
        # each (case position, profile order) combination three times.
        for i in range(2*BLOCKS):
            batch, j = divmod(i, 6)
            cases = []
            for slot in (1, 2):
                k = (slot-1+j+batch) % 2
                n, label = CASES[k]
                row = (j+2*(batch//4)+k) % 6
                for pos, offset in enumerate((0, 1, 5, 2, 4, 3), 1):
                    mode = MODES[(row+offset) % 6]
                    cases.append((slot, pos, n, label, key(n, mode)))
            yield i+1, (j+batch//2) % 2, cases
        return

    # A Williams sequence for the four case slots and another for the six
    # strategies. Each batch covers all six mode orders once for each case.
    # Offsets also balance profile order within each mode position (3+3).
    for i in range(BLOCKS):
        batch, j = divmod(i, 6)
        shift = (0, 2, 2, 1, 1, 0)[batch]
        first = (j + (1, 1, 0, 1, 0, 0)[batch] + repeat) % 2
        cases = []
        for slot, delta in enumerate((0, 1, 3, 2), 1):
            k = (i+delta+repeat) % 4
            n, label = CASES[k]
            row = (j+shift+k+3*repeat) % 6
            for pos, offset in enumerate((0, 1, 5, 2, 4, 3), 1):
                mode = MODES[(row+offset) % 6]
                cases.append((slot, pos, n, label, key(n, mode)))
        yield i+1, first, cases


def encode(label, mode):
    return f"{label}:{mode}" if ":" in mode else f"{label}:{mode}:0"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    design = parser.add_mutually_exclusive_group()
    design.add_argument("--small", action="store_true", help="72 jobs with only the small grids")
    design.add_argument("--repeat", action="store_true", help="second case and mode rotation")
    parser.add_argument("--cpus", type=int, nargs=8, default=list(range(0, 16, 2)))
    args = parser.parse_args()
    binary = prepare(args.build, args.output, args.cpus)
    schedule = list(plan(args.repeat, args.small))
    collect(binary, args.output, args.cpus, schedule, len(schedule), WORKERS, encode)
