"""Measure four orders of the two inner send pairs with 16-step traces."""
import argparse
from pathlib import Path

import mixed_arrival_run as base
from mixed_arrival_run import PHASES

MODES = ("direct-i8-o8-pair", "direct-i8-o8-pair-in",
         "direct-i8-o8-pair-out", "direct-i8-o8-pair-down")
EVENTS = base.EVENTS+("receives_ns first_send_ns pre_test_ns "
    "main_wall_ns main_cpu_ns main_voluntary main_involuntary "
    "peer_wall_ns peer_cpu_ns peer_voluntary peer_involuntary").split()


def plan(phase,probe):
    return base.plan(phase,probe,modes=MODES,seed_base=9301)


def window(offset):
    if not 0<=offset<=7:
        raise ValueError("invalid offset")
    start = offset*80//7+1
    return range(start,start+16)


def binary(probe):
    return "mixed_onset_bench" if probe else "mixed_hybrid_bench"


def marker(phase,probe):
    return f"DRNR 256 K=16 4x2 {phase} {binary(probe)} 32 trials/job 16-step windows"


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("root",type=Path)
    parser.add_argument("phases",nargs="+",choices=PHASES)
    args = parser.parse_args()
    for phase in args.phases:
        base.run(args.build,args.root,phase,binary_for=binary,tag=marker,
                 schedule=plan,step_ids=window,event_fields=EVENTS)
