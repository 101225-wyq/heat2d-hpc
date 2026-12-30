"""Run quiet-start recovery experiments on the fixed eight front CPUs."""
import argparse
import csv
import json
from pathlib import Path
import platform
from random import Random
from statistics import median
import subprocess

from hybrid import topology
from stability_run import FOCUS, guarded

STAGES = ("screen","confirm","repeat")
LIMIT = 100


def jobs(stage, choice=None):
    if stage=="repeat":
        if choice not in tuple("BEbe"):
            raise ValueError("repeat needs one of B E b e")
        for j,a in enumerate("ABBABAABBAAB",1):
            line = "ABBA" if a=="A" else "BAAB"
            yield str(j), (line+line[::-1].translate(str.maketrans("AB","BA"))).translate(str.maketrans("AB","F"+choice))
        return
    if stage=="screen":
        modes = "MSBE"
    elif stage=="confirm" and choice in ("B","E"):
        modes = "FM"+choice+choice.lower()
    else:
        raise ValueError("expected screen, confirm B/E or repeat")
    rng = Random(4701 if stage=="screen" else 4801)
    for k in range(4):
        arms = rng.sample(modes,4)
        for j,i in enumerate(rng.sample(range(4),4)):
            row = "".join(arms[(i+x)%4] for x in (0,1,3,2))
            yield str(4*k+j+1), row+row[::-1]


def capture(build,root,stage,choice,power):
    capture_plan(build,root,list(jobs(stage,choice)),power)


def capture_plan(build,root,plan,power,limit=LIMIT,*,explicit_groups=False):
    def read(*cmd):
        return subprocess.check_output(cmd,text=True).strip()
    binary = build/"hybrid_recovery"
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build/"CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release build")
    stamp = binary.stat()
    raw = root/"raw"
    raw.mkdir(parents=True,exist_ok=False)
    (root/"jobs.json").write_text(json.dumps(plan)+"\n")
    (root/"topology.json").write_text(json.dumps(topology())+"\n")
    (root/"environment.txt").write_text("\n".join((
        platform.release(),next(x for x in Path("/proc/cpuinfo").read_text().splitlines()
                                if "model name" in x),"power="+power,
        read("mpicxx","--version").splitlines()[0],read("mpirun","--version").splitlines()[0],
        "OMP_DYNAMIC=false OMP_PROC_BIND=close GOMP_SPINCOUNT=300000 taskset front",
        "adaptive-block8 steps=8,24 cap=normal",read("git","hash-object",binary),
        read("ninja","-C",build,"-t","commands",binary.name).replace(str(Path.cwd()),".")))+"\n")
    launch = guarded("front",raw)
    nx,ny,steps,ranks,team = FOCUS
    for job,order in plan:
        cmd = [binary,*map(str,(nx,ny,steps,team,job,limit)),order]
        if explicit_groups:
            cmd.append("--explicit-groups")
        data = launch(None,ranks,team,cmd)
        if binary.stat().st_mtime_ns!=stamp.st_mtime_ns:
            raise ValueError("build changed mid-run")
        (raw/(job+".csv")).write_text(data)
        rows = list(csv.reader(data.splitlines()))
        checks = [r for r in rows if r[0]=="check"]
        if len(checks)!=6*len(order) or any(not float(r[3])==float(r[4])==0 for r in checks):
            raise ValueError("missing checks or nonzero field error")
        hits = [r[2] for r in rows if r[0]=="group" and int(r[4])]
        times = [max(float(r[3]) for r in rows if r[0]=="rank" and int(r[1])==i+1)
                 for i in range(len(order))]
        print(job,order,"hits="+"".join(hits),"median_ms",round(1000*median(times),2),flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build",type=Path)
    p.add_argument("directory",type=Path)
    p.add_argument("stage",choices=STAGES)
    p.add_argument("--choice")
    p.add_argument("--power",required=True)
    a = p.parse_args()
    capture(a.build,a.directory/a.stage,a.stage,a.choice,a.power)
