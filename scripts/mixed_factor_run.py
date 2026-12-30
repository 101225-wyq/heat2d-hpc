"""Two balanced five-way campaigns. All solves use the uninstrumented direct protocol."""
import argparse
import csv
from hashlib import sha256
from math import isfinite
from pathlib import Path
from random import Random

from mixed_hybrid_run import idle_window, launch, prepare
from mixed_pin_run import CPUS
from mixed_wave_run import PLAIN

PHASES = ("first", "repeat")
# Original direct is an external reference. Factorial cells: 00, 10, 01, 11.
MODES = ("direct", "direct-wide", "direct-cut", "direct-face", "direct-tuned")
JOBS = "job block attempt mean_busy peak_busy job_s".split()
REPEATS = 8
BLOCKS = 3
PER_BLOCK = 20


def design(phase):
    """Balance position AND immediately preceding mode, even across quintets."""
    rng = Random(8301+PHASES.index(phase))
    for block in range(1,BLOCKS+1):
        base = []
        for _ in range(REPEATS):
            order = sorted(range(5), key=lambda _: rng.random())
            if base and order[0]==base[-1]:
                order = order[1:]+order[:1]
            base.extend(order)
        # For any two distinct labels x,y, the 20 affine maps modulo 5
        # take (x,y) to every ordered pair of distinct labels exactly once.
        maps = [(a,b) for a in range(1,5) for b in range(5)]
        for i,(a,b) in enumerate(sorted(maps,key=lambda _: rng.random()),1):
            seq = tuple(MODES[(a*k+b)%5] for k in base)
            yield (block-1)*PER_BLOCK+i, block, seq


def run(build, root, phase):
    folder = root/phase
    binary = prepare(build, folder, list(CPUS))
    env = folder/"environment.txt"
    env.write_text(env.read_text().replace(", 96 independent diagnostic steps","")
                   + f"4x2 DRNR 256, K=16, plain only, {phase}, {REPEATS} trials per mode per job\n"
                   + f"{binary.name} SHA256 {sha256(binary.read_bytes()).hexdigest()}\n")
    with ((folder/"jobs.csv").open("x",newline="") as jf,
          (folder/"records.csv").open("x",newline="") as rf):
        jobs, raw = [csv.writer(f,lineterminator="\n") for f in (jf,rf)]
        jobs.writerow(JOBS)
        raw.writerow(PLAIN)
        for job, block, modes in design(phase):
            cases = [(256,f"DRNR:{m}:16:plain") for m in modes]
            gate = idle_window(CPUS)
            lines, elapsed = launch(binary, CPUS, 4, 0, cases)
            for slot,(mode,row) in enumerate(zip(modes,lines,strict=True),1):
                if (len(row)!=6 or row[:2]!=["plain",cases[slot-1][1]]
                        or not all(isfinite(float(x)) for x in row[2:])
                        or not 0<float(row[2])<=float(row[3])
                        or not all(0<=float(x)<=1e-12 for x in row[-2:])):
                    raise ValueError(f"invalid plain trial: {job}/{slot}")
                raw.writerow([job, slot, mode, *row[2:]])
            jobs.writerow([job,block,*gate,elapsed])
            jf.flush()
            rf.flush()
            print(f"{phase} job {job}: {elapsed:.2f}s",flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("root",type=Path)
    parser.add_argument("phases",nargs="+",choices=PHASES)
    args = parser.parse_args()
    for phase in args.phases:
        run(args.build,args.root,phase)
