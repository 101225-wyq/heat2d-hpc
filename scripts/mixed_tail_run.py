"""Balanced six-mode trials of small mixed-wall solves on four ranks."""
import argparse
from pathlib import Path

from mixed_hybrid_run import prepare
from mixed_overlap_run import collect
from mixed_progress_run import WORKERS as PROGRESS

MODES = ("blocking", "poll", "recv", "staged", "direct", "shift")
LAYOUTS = ("DRNR", "RNDR")
BLOCKS = 72
WORKERS = PROGRESS + ("recv_wait_s send_wait_s independent_rows edge_rows "
                      "loop_s cpu_s involuntary voluntary").split()


def plan(repeat=False):
    # Six balanced sequences per batch. Each sequence sees each combination
    # of case slot and profile order three times in each separate campaign.
    for i in range(BLOCKS):
        batch, j = divmod(i, 6)
        cases = []
        for slot in (1, 2):
            k = (slot-1+j+batch+repeat) % 2
            row = (j+2*(batch//4)+k+3*repeat) % 6
            for pos, offset in enumerate((0, 1, 5, 2, 4, 3), 1):
                cases.append((slot, pos, 256, LAYOUTS[k], MODES[(row+offset) % 6]))
        yield i+1, (j+batch//2+repeat) % 2, cases


def encode(label, mode):
    interval = 0 if mode == "blocking" else 16
    return f"{label}:{mode}:{interval}:trace"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeat", action="store_true")
    parser.add_argument("--cpus", type=int, nargs=8, default=list(range(0, 16, 2)))
    args = parser.parse_args()
    binary = prepare(args.build, args.output, args.cpus)
    collect(binary, args.output, args.cpus, plan(args.repeat), BLOCKS, WORKERS, encode)
