"""Single-host front-placement study. Keep the measured eight-step stencil fixed."""
import argparse
import json
from pathlib import Path
import platform
from statistics import median
import subprocess

from hybrid import topology
from round_run import LATIN
from stability_run import FOCUS, guarded
from wave_report import p90

BASE = "8,24"
PANELS = ((BASE, "8,48", "16,24", "16,48"), (BASE, "8,16", "8,24,56", "8,24,72"))


def jobs(stage, choice=None):
    if stage == "survey":
        for i in range(6):
            yield f"d{i+1}", "diag", BASE, 12
    elif stage == "screen":
        for i, order in enumerate(LATIN):
            for panel in (i%2, 1-i%2):
                for letter in order:
                    spec = PANELS[panel][ord(letter)-65]
                    yield f"p{panel+1}{i+1}{letter}", "time", spec, 8
    elif stage in ("cap","repeat"):
        order = "ABBABAABBAAB" if stage=="cap" else "BAABABBAABBA"
        for i, letter in enumerate(order, 1):
            yield f"{i}{letter}", "paired", BASE, 8
    elif stage=="capdiag":
        for i, order in enumerate(("AB","BA","BA","AB"), 1):
            for letter in order:
                yield f"{i}{letter}", "diag", BASE, 12
    elif stage in ("confirm","diagnose","paired"):
        if choice==BASE or not any(choice in panel for panel in PANELS):
            raise ValueError("expected a non-baseline candidate")
        if stage == "paired":
            for i, letter in enumerate("ABBABAAB", 1):
                yield f"{i}{letter}", "paired", choice, 8
            return
        phase = "time" if stage=="confirm" else "diag"
        for i in range(8 if phase=="time" else 4):
            for letter in ("AB","BA","BA","AB")[i%4]:
                yield f"{i+1}{letter}", phase, BASE if letter=="A" else choice, 12
    else:
        raise ValueError(stage)


def capture(build, root, stage, power, choice):
    def read(*args):
        return subprocess.check_output(args,text=True).strip()
    binary = build/("hybrid_adaptive" if stage in ("paired","cap","repeat") else "hybrid_rounds")
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build/"CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    read("cmake","--build",build,"--target",binary.name)
    identity = binary.stat()
    plan = list(jobs(stage,choice))
    raw = root/"raw"
    raw.mkdir(parents=True,exist_ok=False)
    (root/"topology.json").write_text(json.dumps(topology())+"\n")
    (root/"jobs.json").write_text(json.dumps(plan)+"\n")
    info = [platform.release(), next(s for s in Path("/proc/cpuinfo").read_text().splitlines()
                                    if "model name" in s), "power="+power,
            read("mpicxx","--version").splitlines()[0],read("mpirun","--version").splitlines()[0],
            "OMP_DYNAMIC=false OMP_PROC_BIND=close GOMP_SPINCOUNT=300000 taskset front",
            "sched_schedstats="+Path("/proc/sys/kernel/sched_schedstats").read_text().strip(),
            read("git","hash-object",binary),
            read("ninja","-C",build,"-t","commands",binary.name).replace(str(Path.cwd()),".")]
    (root/"environment.txt").write_text("\n".join(info)+"\n")
    launch = guarded("front",raw)
    nx,ny,steps,ranks,team = FOCUS
    for name,phase,spec,repeats in plan:
        cmd = [binary,*map(str,(nx,ny,steps,team)),name,str(repeats),phase,"adaptive-block8",spec]
        if phase=="paired":
            cmd = [binary,*map(str,(nx,ny,steps,team)),name[-1],
                   "cap-time" if stage in ("cap","repeat") else "timing-time",spec]
        if stage=="capdiag" and name.endswith("B"):
            cmd.append("--relax-cap")
        rows = launch(None,ranks,team,cmd)
        if binary.stat().st_mtime_ns!=identity.st_mtime_ns:
            raise ValueError("binary changed")
        (raw/(name+".csv")).write_text(rows)
        ms = [1000*float(r.split(",")[2]) for r in rows.splitlines() if r.startswith("solve,")]
        if phase=="paired":
            ms = [1000*float(r.split(",")[4]) for r in rows.splitlines() if r.startswith("time,")]
        if len(ms)!=repeats*(2 if phase=="paired" else 1):
            raise ValueError("missing solves")
        print(name,phase,spec,round(median(ms),2),round(p90(ms),2),flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build",type=Path)
    p.add_argument("directory",type=Path)
    p.add_argument("stage",choices=["survey","screen","confirm","diagnose","paired","cap","capdiag","repeat"])
    p.add_argument("--power",required=True)
    p.add_argument("--choice")
    a = p.parse_args()
    capture(a.build,a.directory/a.stage,a.stage,a.power,a.choice)
