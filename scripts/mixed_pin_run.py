"""Balanced exchanges of MPI rank pairs and OpenMP roles on a fixed CPU set."""
import argparse
from pathlib import Path

from mixed_hybrid_run import prepare
from mixed_overlap_run import collect
from mixed_tail_run import WORKERS, encode

CPUS = tuple(range(0, 16, 2))
LAYOUTS = ("DRNR",)*6 + ("RNDR",)*2
CASES = [(s, 1, 256, label, "direct") for s, label in enumerate(LAYOUTS, 1)]


def binding(mask, cpus=CPUS):
    # The high bits swap whole rank pairs. Bit zero only exchanges roles.
    if mask not in range(10) or len(cpus) != 8 or len(set(cpus)) != 8:
        raise ValueError("expected a binding in 0..9 and eight distinct CPUs")
    if mask < 8:
        return [cpus[i ^ mask] for i in range(8)]
    result = list(cpus)
    if mask == 8:
        result[:2], result[6:] = result[6:], result[:2]
    else:
        result[1], result[7] = result[7], result[1]
    return result


def design(repeat=False):
    """job -> (paired block, position, mask, profile_first). One mpirun per job."""
    order = (0, 1, 7, 2, 6, 3, 5, 4)
    result = {}
    for b in range(16):
        half, index = divmod(b, 8)
        # Rotate all rows of a Williams design once per half. Reverse the
        # diagnostic order on the second visit to a given row and slot.
        row = (index*(5 if repeat else 3) + 3*half + 2*repeat) % 8
        first = (row + half + repeat) % 2
        for pos, offset in enumerate(order, 1):
            mask = (row + offset) % 8
            if repeat:
                mask = (3*mask+1) % 8
            result[8*b+pos] = (b+1, pos, mask, first)
    return result


def focus_design():
    """Compare reversal to exchanges of the two outer pairs or just their peers."""
    masks = (0, 6, 8, 9)
    jobs = {}
    for b in range(24):
        batch, index = divmod(b, 4)
        row = (index + batch) % 4
        first = (row + batch) % 2
        for pos, delta in enumerate((0, 1, 3, 2), 1):
            jobs[4*b+pos] = (b+1, pos, masks[(row+delta) % 4], first)
    return jobs


def schedule(jobs):
    return [(job, first, CASES) for job, (_, _, _, first) in jobs.items()]


def placements(jobs, cpus):
    return {job: binding(mask, cpus) for job, (_, _, mask, _) in jobs.items()}


def run(build, output, cpus, repeat, focus=False):
    binary = prepare(build, output, cpus)
    jobs = focus_design() if focus else design(repeat)
    with (output/"environment.txt").open("a") as log:
        print("mixed_pin repeat", int(repeat), file=log)
        if focus:
            print("focus: 0/6 as below; 8 swaps outer ranks; 9 swaps only outer peers", file=log)
        print("2*rank+thread XOR mask, direct K=16; six DRNR then two RNDR per job", file=log)
    collect(binary, output, cpus, schedule(jobs), len(jobs), WORKERS, encode,
            placements=placements(jobs, cpus))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    phase = parser.add_mutually_exclusive_group()
    phase.add_argument("--repeat", action="store_true")
    phase.add_argument("--focus", action="store_true")
    parser.add_argument("--cpus", type=int, nargs=8, default=CPUS)
    args = parser.parse_args()
    run(args.build, args.output, args.cpus, args.repeat, args.focus)
