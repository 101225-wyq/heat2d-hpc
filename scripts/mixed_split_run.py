"""Balanced direct split search, followed by two separate confirmation campaigns."""
import argparse
import csv
from hashlib import sha256
from math import isfinite
from pathlib import Path
from random import Random

from mixed_factor_report import stats
from mixed_factor_run import JOBS
from mixed_hybrid_run import idle_window, launch, prepare
from mixed_pin_run import CPUS
from mixed_wave_run import PLAIN

ROWS = (0,4,8)
GRID = tuple(f"direct-i{i}-o{o}" for i in ROWS for o in ROWS)
MODES = GRID+("direct-tuned","direct-balance")
INCUMBENT = GRID[-1]
PHASES = ("screen","first","repeat")
BLOCKS = 2


def config(phase):
    if phase not in PHASES:
        raise ValueError("bad phase")
    return (GRID,4) if phase=="screen" else (MODES,6)


def plan(phase):
    """Odd-order Williams sequences. Each block balances position and
    ordered predecessors within every round. Do not repeat across rounds.
    """
    modes,visits = config(phase)
    n = len(modes)
    order = [0]+[k for j in range(1,n//2+1) for k in (j,-j)]
    rng = Random(8701+PHASES.index(phase))
    for b in range(BLOCKS):
        labels = rng.sample(modes,n)
        rows = [(k,s) for k in range(n) for s in (1,-1)]
        for pos,(shift,direction) in enumerate(rng.sample(rows,len(rows)),1):
            seq = []
            for visit in range(visits):
                seq.extend(labels[(shift+visit+direction*j)%n] for j in order)
            yield b*2*n+pos,b+1,seq


def choose(times):
    """Minimize the worse of both ratios to fixed i8-o8, then their sum.
    Hold out i8-o8 itself. A challenger is not automatically an improvement.
    """
    base = stats(times[INCUMBENT])
    def score(m):
        ratios = [x/y for x,y in zip(stats(times[m]),base)]
        return max(ratios),sum(ratios),m
    return min(GRID[:-1],key=score)


def marker(phase):
    return f"DRNR N=256 96 steps 4x2 K=16 plain {phase} visits={config(phase)[1]}"


def campaign(build,folder,phase):
    binary = prepare(build,folder,list(CPUS))
    env = folder/"environment.txt"
    env.write_text(env.read_text().replace(", 96 independent diagnostic steps","")
                   + marker(phase)+"\n"+f"SHA256 {sha256(binary.read_bytes()).hexdigest()}\n")
    times = {m:[] for m in config(phase)[0]}
    with ((folder/"jobs.csv").open("x",newline="") as jf,
          (folder/"records.csv").open("x",newline="") as rf):
        jobs,records = [csv.writer(f,lineterminator="\n") for f in (jf,rf)]
        jobs.writerow(JOBS)
        records.writerow(PLAIN)
        for job,block,modes in plan(phase):
            args = [(256,f"DRNR:{m}:16:plain") for m in modes]
            gate = idle_window(CPUS)
            lines,elapsed = launch(binary,CPUS,4,0,args)
            for slot,(m,row) in enumerate(zip(modes,lines,strict=True),1):
                if (len(row)!=6 or row[:2]!=["plain",args[slot-1][1]]
                        or not all(isfinite(float(x)) for x in row[2:])
                        or not 0<float(row[2])<=float(row[3])
                        or not all(0<=float(x)<=1e-12 for x in row[-2:])):
                    raise ValueError(f"bad solve {job}/{slot}")
                records.writerow([job,slot,m,*row[2:]])
                times[m].append(float(row[2]))
            jobs.writerow([job,block,*gate,elapsed])
            jf.flush()
            rf.flush()
            print(f"{phase} job {job}: {elapsed:.2f}s",flush=True)
    return times


def run(build,root):
    root.mkdir(parents=True,exist_ok=True)
    if any((root/name).exists() for name in (*PHASES,"choice.txt")):
        raise FileExistsError("use a new directory for each campaign")
    choice = choose(campaign(build,root/"screen","screen"))
    with (root/"choice.txt").open("x") as f:
        print(choice,file=f)
    print("Locked before confirmation:",choice,flush=True)
    for phase in PHASES[1:]:
        campaign(build,root/phase,phase)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("root",type=Path)
    args = parser.parse_args()
    run(args.build,args.root)
