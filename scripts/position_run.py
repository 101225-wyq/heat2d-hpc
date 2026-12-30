"""Fixed front CPU set. Rotate MPI pairs and swap primary/worker places."""
import argparse
import csv
import json
from pathlib import Path
import platform
from statistics import median
import subprocess

from hybrid import topology
from stability_run import FOCUS, guarded
from wave_report import p90

CODES = "ABCDEFGH"
STAGES = ("static","cross","screen","track","paired","fixed","repeat","rotate","flip")


def mapping(cpus, code):
    if len(cpus)!=8 or len(set(cpus))!=8 or code not in (*CODES,"I","J"):
        raise ValueError("invalid mapping")
    offset = CODES.index(code)%4 if code in CODES else 0
    result = []
    for rank in range(4):
        j = 2*((rank+offset)%4)
        flip = code in "EFGH" or code==("J" if rank%2 else "I")
        result.extend(cpus[j:j+2][::-1 if flip else 1])
    return result


def latin(i):
    # Every ordered pair once per eight jobs; every layout in every position.
    return "".join(CODES[(i+x)%8] for x in (0,1,7,2,6,3,5,4))


def jobs(stage, choice=None):
    if stage=="static":
        for i,seq in enumerate((latin(0),latin(0)[::-1]),1):
            for code in seq:
                yield f"{i}{code}", "diag", code, code*12
    elif stage in ("cross","screen"):
        for i in range(8):
            # Each cohort of eight consecutive solves uses every permutation.
            seq = "".join(latin((i+j)%8) for j in (0,3,6))
            yield f"{i+1}A", "diag" if stage=="cross" else "time", "A", seq
    elif stage in ("rotate","flip"):
        # Keep each map for two consecutive solves. Contrast the first
        # (swapped) with the second (same place, same checks) transition.
        for i,a in enumerate(CODES):
            b = CODES[i^4] if stage=="flip" else CODES[4*(i//4)+(i+1)%4]
            yield f"{i+1}A", "diag", "A", (a+a+b+b)*6
    elif stage=="track":
        # Three solves at the reference position, then three on one
        # treatment. Include a sham rebind (A) to measure natural drift.
        for i in range(12):
            order = ("ABFE","BEAF","EFBA","FAEB")[i%4]
            yield f"{i+1}A", "diag", "A", "".join("AAA"+c*3 for c in order)
    elif stage in ("paired","fixed","repeat"):
        if choice not in tuple("BCDEFGHIJ"):
            raise ValueError("specify a non-baseline candidate")
        order = "ABBABAABBAAB"
        if stage=="fixed":
            for i,v in enumerate(order[:8],1):
                for code in ("A"+choice if v=="A" else choice+"A"):
                    yield f"{i}{code}", "time", code, code*12
        else:
            for i,v in enumerate(order,1):
                s = "ABBABAAB"*2
                if (v=="B") != (stage=="repeat"):
                    s = s.translate(str.maketrans("AB","BA"))
                yield f"{i}A", "time", "A", s.replace("B",choice)
    else:
        raise ValueError(stage)


def capture(build, root, stage, choice, power):
    def read(*args):
        return subprocess.check_output(args,text=True).strip()
    binary = build/"hybrid_rounds"
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build/"CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    plan = list(jobs(stage,choice))
    raw = root/"raw"
    raw.mkdir(parents=True,exist_ok=False)
    (root/"topology.json").write_text(json.dumps(topology())+"\n")
    (root/"jobs.json").write_text(json.dumps(plan)+"\n")
    (root/"environment.txt").write_text("\n".join((
        platform.release(),next(x for x in Path("/proc/cpuinfo").read_text().splitlines()
                                if "model name" in x), "power="+power,
        read("mpicxx","--version").splitlines()[0],read("mpirun","--version").splitlines()[0],
        "OMP_DYNAMIC=false OMP_PROC_BIND=close GOMP_SPINCOUNT=300000 taskset front",
        "adaptive-block8 steps=8,24 cap=normal",read("git","hash-object",binary),
        read("ninja","-C",build,"-t","commands",binary.name).replace(str(Path.cwd()),".")))+"\n")
    stamp = binary.stat()
    launch = guarded("front",raw,lambda cpus,name: mapping(cpus,name[-1]))
    nx,ny,steps,ranks,team = FOCUS
    for name,phase,initial,seq in plan:
        cmd = [binary,*map(str,(nx,ny,steps,team)),name,str(len(seq)),phase,"adaptive-block8","8,24"]
        if stage not in ("static","fixed"):
            cmd += ["--placements",seq]
        rows = launch(None,ranks,team,cmd)
        if binary.stat().st_mtime_ns!=stamp.st_mtime_ns:
            raise ValueError("changed binary")
        (raw/(name+".csv")).write_text(rows)
        solves = [r for r in csv.reader(rows.splitlines()) if r[0]=="solve"]
        if len(solves)!=len(seq) or any(not float(r[3])==float(r[4])==0 for r in solves):
            raise ValueError("missing solve or nonzero error")
        ms = [1000*float(r[2]) for r in solves]
        print(name,phase,initial,round(median(ms),2),round(p90(ms),2),sum(t>100 for t in ms),flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build",type=Path)
    p.add_argument("root",type=Path)
    p.add_argument("stage",choices=STAGES)
    p.add_argument("--choice")
    p.add_argument("--power",required=True)
    args = p.parse_args()
    capture(args.build,args.root/args.stage,args.stage,args.choice,args.power)
