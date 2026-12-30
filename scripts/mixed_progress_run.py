"""Screen MPI_Test intervals, then validate chosen intervals in fresh jobs."""
import argparse
import csv
from itertools import permutations, product
from pathlib import Path

from mixed_hybrid_run import prepare
from mixed_overlap_run import WORKERS as ORIGINAL, collect

CASES = tuple(product((256, 1024), ("DRNR", "RNDR")))
INTERVALS = (1, 4, 16, 64)
WORKERS = ORIGINAL + "test_s test_calls test_done test_sweeps".split()
DESIGN = ["blocks", "small", "large"]


def modes(n, small, large):
    if (small, large) == (0, 0):
        strides = INTERVALS
    elif small in INTERVALS[:-1] and large in INTERVALS:
        strides = (small if n == 256 else large,)
    else:
        raise ValueError("invalid polling plan")
    return ("blocking", "overlap", *(f"poll{k}" for k in strides))


def plan(small, large, repeat=False):
    # Screen: balanced six-treatment Williams order. Confirmation: all
    # permutations of the two controls and one locked candidate per mesh.
    for i in range(36 if small else 24):
        batch, index = divmod(i, 6)
        if repeat and not small:
            raise ValueError("repeat requires selected intervals")
        # In the initial confirmation the 6x6 rotation gave 8..10 visits
        # per case slot. Opposite offsets in the extra two batches give 9.
        shift = (0, 1, 2, 3, 0, 2)[batch] if repeat else batch
        cases = []
        for slot, delta in enumerate((0, 1, 3, 2), 1):
            k = (index + shift + delta) % 4
            n, label = CASES[k]
            choices = modes(n, small, large)
            if small:
                order = tuple(permutations(choices))[(index+k) % 6]
            else:
                order = [choices[(index+k+j) % 6] for j in (0, 1, 5, 2, 4, 3)]
            cases.extend((slot, pos, n, label, m) for pos, m in enumerate(order, 1))
        yield i+1, (batch+index) % 2, cases


def encode(label, mode):
    if mode.startswith("poll"):
        return f"{label}:poll:{mode[4:]}"
    return f"{label}:{mode}:0"


def select(summary):
    # Predefined minimax scores. The small-grid objective protects both
    # layouts' tails. The large-grid objective targets DRNR specifically.
    with summary.open(newline="") as f:
        table = {(int(r["N"]), r["layout"], r["mode"]): r for r in csv.DictReader(f)}
    if set(table) != {(n, l, m) for n, l in CASES for m in modes(n, 0, 0)}:
        raise ValueError("need a full scan summary")

    def value(n, label, mode, key):
        return float(table[n, label, mode][key])

    def tail(k):
        return max(value(256, l, f"poll{k}", "p90_ms") /
                   min(value(256, l, m, "p90_ms") for m in ("blocking", "overlap"))
                   for l in ("DRNR", "RNDR"))

    def drnr(k):
        return max(value(1024, "DRNR", f"poll{k}", key) / value(1024, "DRNR", "overlap", key)
                   for key in ("median_ms", "p90_ms", "mpi_ms"))

    # At N=256, K=64 never polls. It is a negative control only.
    return min(INTERVALS[:-1], key=tail), min(INTERVALS, key=drnr)


def run(build, directory, cpus, screen, repeat=False):
    if repeat and not screen:
        raise ValueError("--repeat requires --screen")
    small, large = select(screen) if screen else (0, 0)
    blocks = 36 if small else 24
    binary = prepare(build, directory, cpus)
    with (directory/"design.csv").open("w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([DESIGN, [blocks, small, large]])
    collect(binary, directory, cpus, plan(small, large, repeat), blocks, WORKERS, encode)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--screen", type=Path, help="lock intervals from a completed scan summary.csv")
    parser.add_argument("--repeat", action="store_true", help="exactly balance all four case slots")
    parser.add_argument("--cpus", type=int, nargs=8, default=list(range(0, 16, 2)))
    options = parser.parse_args()
    run(options.build, options.output, options.cpus, options.screen, options.repeat)
