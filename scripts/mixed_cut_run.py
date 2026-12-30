"""Compare direct kernels under the original pinning. Alternate 3 plain jobs with 1 probe job."""
import argparse
import csv
import gzip
from hashlib import sha256
from math import isfinite
from pathlib import Path

from mixed_factor_run import JOBS, MODES as OLD, PHASES, PER_BLOCK, PLAIN, design
from mixed_hybrid_run import idle_window, launch, prepare
from mixed_pin_run import CPUS
from mixed_wave_run import EVENTS

MODES = ("direct-balance", *OLD[1:])
RECORD = PLAIN[:3]+["offset"]+PLAIN[3:]


def plan(phase, probe):
    # Keep the previous 20-job position and predecessor balance for the
    # four cells. Replace only the external reference by the new candidate.
    for job,block,seq in design(phase):
        modes = [MODES[0] if m==OLD[0] else m for m in seq]
        if not probe:
            yield job,block,[(m,-1) for m in modes]
        else:
            if job>PER_BLOCK:
                return
            cases = []
            # Four quintets per job. Each mode sees all eight offsets ten
            # times per batch. At each offset, sample first exactly five times.
            for i,m in enumerate(modes[:20]):
                q = i//5
                offset = (q+4*((job-1)%2)+2*PHASES.index(phase))%8
                pair = [offset,-1] if ((job-1)//2+q)%2 else [-1,offset]
                cases.extend((m,v) for v in pair)
            yield job,block,cases


def binary_name(probe):
    return "mixed_cut_bench" if probe else "mixed_hybrid_bench"


def marker(phase,probe):
    return f"DRNR 256 K=16 4x2 {phase} {binary_name(probe)} 40 trials/job"


def isolated_steps(offset):
    return range(offset+1,97,8)


def campaign(build,root,phase,probe,*,binary_for=binary_name,tag=marker,
             schedule=plan,event_fields=EVENTS,window=idle_window,step_ids=isolated_steps):
    folder = root/(phase+("-probe" if probe else ""))
    binary = prepare(build,folder,list(CPUS)).with_name(binary_for(probe))
    env = folder/"environment.txt"
    env.write_text(env.read_text().replace(", 96 independent diagnostic steps","")
                   + tag(phase,probe)+"\n"+f"SHA256 {sha256(binary.read_bytes()).hexdigest()}\n")
    with ((folder/"jobs.csv").open("x",newline="") as jf,
          (folder/"records.csv").open("x",newline="") as rf):
        jobs,records = [csv.writer(f,lineterminator="\n") for f in (jf,rf)]
        jobs.writerow(JOBS)
        records.writerow(RECORD)
        if probe:
            steps = gzip.open(folder/"steps.csv.gz","xt",newline="",compresslevel=4)
            events = csv.writer(steps,lineterminator="\n")
            events.writerow(event_fields)
        try:
            for job,block,cases in schedule(phase,probe):
                args = [(256,f"DRNR:{m}:16:"+("plain" if v<0 else f"s{v}")) for m,v in cases]
                gate = window(CPUS)
                lines,elapsed = launch(binary,CPUS,4,0,args)
                rows = iter(lines)
                for slot,(m,v) in enumerate(cases,1):
                    row = next(rows,[])
                    if (len(row)!=6 or row[:2]!=["plain",args[slot-1][1]]
                            or not all(isfinite(float(x)) for x in row[2:])
                            or not 0<float(row[2])<=float(row[3])
                            or not all(0<=float(x)<=1e-12 for x in row[-2:])):
                        raise ValueError(f"bad solve {job}/{slot}")
                    records.writerow([job,slot,m,v,*row[2:]])
                    if v<0:
                        continue
                    for step in step_ids(v):
                        for rank in range(4):
                            line = next(rows,[])
                            if line[:3]!=["step",str(rank),str(step)] or len(line)!=len(event_fields)-2:
                                raise ValueError("bad cut trace")
                            events.writerow([job,slot,m,*line[1:]])
                if next(rows,None) is not None:
                    raise ValueError("unexpected extra rows")
                jobs.writerow([job,block,*gate,elapsed])
                jf.flush()
                rf.flush()
                print(f"{folder.name} job {job}: {elapsed:.2f}s", flush=True)
                yield job
        finally:
            if probe:
                steps.close()


def run(build,root,phase):
    profiles = campaign(build,root,phase,True)
    for j in campaign(build,root,phase,False):
        if j%3==0 and next(profiles)!=j//3:
            raise ValueError("incorrect probe schedule")
    if next(profiles,None) is not None:
        raise ValueError("too many probe jobs")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("root",type=Path)
    parser.add_argument("phases",nargs="+",choices=PHASES)
    args = parser.parse_args()
    for phase in args.phases:
        run(args.build,args.root,phase)
