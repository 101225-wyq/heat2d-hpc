"""Fixed inner quota. Balance job position and immediate predecessors under DRNR."""
import argparse
import csv
import os
import time
from itertools import permutations
from pathlib import Path
from random import Random

from mixed_cut_run import EVENTS as ORIGINAL, PHASES, campaign
from mixed_parallel_run import activity

MODES = ("direct-i8-o0", "direct-i8-o4", "direct-i8-o8", "direct-i8-o8-4")
REFERENCE, CANDIDATE = MODES[-2:]
EVENTS = ORIGINAL+["sweep_ns","done_mask"]


GATE = "job windows other_busy sibling_peak_busy".split()


def guarded_window(cpus,path,job):
    # Check the rest of the guest at the same instant. Never drop or
    # replace a solve once mpirun has started. Persist long waits too.
    all_cpus = sorted(os.sched_getaffinity(0))
    selected = {f"cpu{n}" for n in cpus}
    siblings = set()
    for c in cpus:
        group = Path(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list")
        for piece in group.read_text().strip().split(","):
            ends = list(map(int,piece.split("-")))
            siblings.update(f"cpu{n}" for n in range(ends[0],ends[-1]+1))
    siblings -= selected
    for n in range(1,4501):
        a = activity(all_cpus)
        time.sleep(.4)
        b = activity(all_cpus)
        busy = {c:1-(b[c][1]-a[c][1])/max(1,b[c][0]-a[c][0]) for c in a}
        mean = sum(busy[c] for c in selected)/len(cpus)
        peak = max(busy[c] for c in selected)
        sibling = max((busy[c] for c in siblings if c in busy),default=0.)
        rest = sum(v for c,v in busy.items() if c not in selected)
        if mean<=.05 and peak<=.25 and sibling<=.25 and rest<=1.5:
            with path.open("a",newline="") as f:
                writer = csv.writer(f,lineterminator="\n")
                if job==1:
                    writer.writerow(GATE)
                writer.writerow([job,n,rest,sibling])
            return n,mean,peak
        if n%150==0:
            print(f"{path.parent.name} job {job}: waiting for load, {n} windows",flush=True)
    raise RuntimeError("guest remained busy for 30 minutes")


def plan(phase,probe,*,modes=MODES,seed_base=8901):
    # Each 24-job block permutes all four labels. Consecutive visits
    # rotate by one position, with distinct labels even across rounds.
    seed = seed_base+PHASES.index(phase)
    rng = Random(seed+10*probe)
    for block in range(1,2 if probe else 3):
        orders = list(permutations(modes))
        rng.shuffle(orders)
        for k,names in enumerate(orders):
            cases = []
            for visit in range(4 if probe else 8):
                offset = (visit+4*(k%2)+2*PHASES.index(phase))%8
                sample_first = (k//2+visit)%2
                for pos in (0,1,3,2):
                    mode = names[(pos+visit)%4]
                    if probe:
                        pair = [offset,-1] if sample_first else [-1,offset]
                        cases.extend((mode,v) for v in pair)
                    else:
                        cases.append((mode,-1))
            yield (block-1)*24+k+1,block,cases


def binary(probe):
    return "mixed_arrival_bench" if probe else "mixed_hybrid_bench"


def marker(phase,probe):
    return f"DRNR 256 K=16 4x2 {phase} {binary(probe)} 32 trials/job candidate={CANDIDATE}"


def run(build,root,phase,*,binary_for=binary,tag=marker,schedule=plan,
        event_fields=EVENTS,**options):
    if (root/phase).exists() or (root/(phase+"-probe")).exists():
        raise FileExistsError("use a fresh directory")
    def jobs(probe):
        folder = root/(phase+("-probe" if probe else ""))
        ids = iter(range(1,49))
        def check(cpus):
            return guarded_window(cpus,folder/"gate.csv",next(ids))
        return campaign(build,root,phase,probe,binary_for=binary_for,tag=tag,
                        schedule=schedule,event_fields=event_fields,window=check,**options)
    diagnostic = jobs(True)
    for job in jobs(False):
        if not job%2 and next(diagnostic)!=job//2:
            raise ValueError("probe job out of order")
    if next(diagnostic,None) is not None:
        raise ValueError("too many diagnostic jobs")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("root",type=Path)
    parser.add_argument("phases",nargs="+",choices=PHASES)
    args = parser.parse_args()
    for phase in args.phases:
        run(args.build,args.root,phase)
