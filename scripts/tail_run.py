"""Tail study. Reuse the V3.2 placement, quiet-start gate and balanced four-mode order."""
import argparse
import json
from pathlib import Path

from simd_run import output
from stability_run import FOCUS, capture, topology
from wave_run import METRICS as BASE

MODES = ("blend", "early", "tile4", "tile8")
FRONT_MODES = ("blend", "tile8", "front4", "front8")
METRICS = BASE + ("primary_bulk_wait primary_edge_wait edge_exchange blocks max_wait "
                  "worker_bulk_wait worker_edge_wait").split()
JOBS = [FOCUS, (2305,1907,69,4,2), (1919,1667,103,2,4), (1571,1453,96,4,2)]
CONFIRM = [FOCUS, (2305,1907,69,4,2), (2137,1729,87,3,2), (1921,1537,95,2,4)]


FRONT = [FOCUS, JOBS[1], CONFIRM[-1]]


def batches(confirm=False, front=False):
    cases = CONFIRM if confirm else JOBS
    phases = [("time", 2)] if confirm else [("time", 3), ("diagnose", 1)]
    if front:
        cases = FRONT
        phases = [("time", 2), ("diagnose", 1)]
    for phase, pairs in phases:
        for i in range(pairs):
            order = cases[i:] + cases[:i]
            for batch, rows in [("A", order), ("B", reversed(order))]:
                yield f"{phase}{i+1}{batch}", [(phase,batch,*case) for case in rows]


def collect(build, root, power, confirm, front):
    output("cmake", "--build", build, "--target", "hybrid_adaptive")
    root.mkdir(parents=True, exist_ok=False)
    (root/"topology.json").write_text(json.dumps(topology())+"\n")
    for name, jobs in batches(confirm, front):
        print(name, flush=True)
        capture(build, root/name, power, "spread", lambda: jobs,
                "front-" if front else "tail-", METRICS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--power", default="unrecorded")
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument("--confirm", action="store_true")
    stage.add_argument("--front", action="store_true")
    args = parser.parse_args()
    collect(args.build, args.output, args.power, args.confirm, args.front)
