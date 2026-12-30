"""Compare split damping and paired row updates in a balanced two-factor design."""
import argparse
import json
from pathlib import Path

from selection_run import TRIAL
from stability_run import FOCUS, best, capture, topology

MODES = ("lite", "damped", "wave", "blend")
JOBS = [FOCUS, (1571,1453,96,4,2), (2017,1763,97,2,4), (1901,1549,79,3,2)]
HOLDOUT = [FOCUS, (1637,1379,87,4,2), (1919,1667,103,2,4), (2305,1907,69,4,2)]
METRICS = TRIAL + ("rank elapsed cpu voluntary involuntary minor major exchange "
                   "primary finish worker worker_finish rows").split()


def batches(confirm=False):
    # Rotate the first case, reversing each A/B pair. Never use diagnostic
    # timings for speedups. Both phases check all ranks and both time layers.
    configs = HOLDOUT if confirm else JOBS
    stages = [("time", 2)] if confirm else [("time", 3), ("diagnose", 1)]
    for phase, pairs in stages:
        for i in range(pairs):
            cases = configs[i:] + configs[:i]
            for batch, order in (("A", cases), ("B", reversed(cases))):
                yield f"{phase}{i+1}{batch}", [(phase, batch, *case) for case in order]


def collect(build, screen, root, power, confirm=False):
    layout = best(screen)
    if topology() != json.loads((screen/"topology.json").read_text()):
        raise ValueError("screen the current CPU topology first")
    root.mkdir(parents=True, exist_ok=False)
    (root/"topology.json").write_text(json.dumps(topology())+"\n")
    print("selected",layout,flush=True)
    for batch, jobs in batches(confirm):
        print(batch, flush=True)
        capture(build, root/batch, power, layout, lambda: jobs, "stable-", METRICS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("screen", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--power", default="unrecorded")
    parser.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    from simd_run import output
    output("cmake", "--build", args.build, "--target", "hybrid_adaptive")
    collect(args.build, args.screen, args.output, args.power, args.confirm)
