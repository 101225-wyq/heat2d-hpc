"""Compare two local gates and two fixed outer quotas using consecutive step pairs."""
import argparse
from pathlib import Path

import mixed_arrival_run as base
from mixed_arrival_run import PHASES

MODES = ("direct-i8-o8", "direct-i8-o8-4", "direct-i8-o8-pair", "direct-i8-o8-4-pair")


def plan(phase,probe):
    return base.plan(phase,probe,modes=MODES,seed_base=9101)


def adjacent(offset):
    # Keep the two steps in a single solve. Never wrap 96 back to 1.
    return [step for n in range(offset+1,96,8) for step in (n,n+1)]


def binary(probe):
    return "mixed_handoff_bench" if probe else "mixed_hybrid_bench"


def marker(phase,probe):
    return f"DRNR 256 K=16 4x2 {phase} {binary(probe)} 32 trials/job adjacent steps"


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("root",type=Path)
    parser.add_argument("phases",nargs="+",choices=PHASES)
    args = parser.parse_args()
    for phase in args.phases:
        base.run(args.build,args.root,phase,binary_for=binary,tag=marker,
                 schedule=plan,step_ids=adjacent)
