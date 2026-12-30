"""Build one trace-free executable per policy, then rotate whole MPI jobs."""
import argparse
import csv
import json
from pathlib import Path
import platform
from statistics import median
import subprocess
from tempfile import TemporaryDirectory

from hybrid import topology
from round_run import LATIN
from stability_run import FOCUS, guarded
from tail_snapshot import HEADER, FLAGS
from wave_report import p90

BASE = "23931e2"
LAYOUTS = ("spread", "front", "back")
STAGES = {
    "confirm": ("fixed", "once", "periodic", "steady8"),
    "match": ("periodic", "steady8", "sparse8", "regular8"),
    "trial": ("periodic", "twice", "direct4", "direct8"),
    "isolate": ("fixed", "once", "periodic", "frozen"),
}
NAMES = {"fixed": "front4", "once": "feedback", "frozen": "periodic"}


def order(stage, layout):
    offset = LAYOUTS.index(layout)
    repeats = 2 if stage == "confirm" else 1
    modes = STAGES[stage]
    for batch in range(4*repeats):
        letters = LATIN[(offset+batch) % 4]
        if batch >= 4:
            letters = letters[::-1]
        for letter in letters:
            yield f"{batch+1}{letter}", modes[ord(letter)-65]


def read(*args):
    return subprocess.check_output(args, text=True).strip()


def prepare_sources(dest, stage, mode, contents):
    """Keep prototype patches and policy choices out of the source tree."""
    driver = dest/"main.cpp"
    driver.write_text(contents.replace("Schedule::adaptive,", "Schedule::"+NAMES.get(mode,mode)+","))
    for name in ("mpi_hybrid.hpp", "adaptive_policy.hpp"):
        content = subprocess.check_output(["git","show",f"{BASE}:src/{name}"])
        if stage=="confirm":
            content = (Path("src")/name).read_bytes()
        if mode=="frozen" and name=="mpi_hybrid.hpp":
            # Measure the same windows, with no movement of the boundary.
            if content.count(b"shift = next;") != 1:
                raise ValueError("unexpected feedback loop")
            content = content.replace(b"shift = next;", b"shift = d.shift;")
        (dest/name).write_bytes(content)
    if stage in ("trial","match"):
        # Apply prototype changes only to a private copy of the base header.
        patch = Path("evidence/hybrid-cadence",stage,"variant.patch").resolve()
        subprocess.run(["patch","-s","--batch","--fuzz=0","mpi_hybrid.hpp",patch],
                       cwd=dest,check=True)
    return driver


def compile_modes(build, tmp, stage, power):
    libs = [build/"libdiffusion.a", build/"libgrid.a"]
    source = Path("tools/tail_snapshot.cpp")
    contents = source.read_text()
    if contents.count("Schedule::adaptive,") != 1:
        raise ValueError("unexpected driver")
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build/"CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    subprocess.run(["git", "diff", "--quiet", BASE, "--", "include", "src",
                    ":(exclude)src/mpi_hybrid.hpp", ":(exclude)src/adaptive_policy.hpp"], check=True)
    info = [platform.release(), next(s for s in Path("/proc/cpuinfo").read_text().splitlines()
                                     if "model name" in s), "power="+power,
            read("mpicxx","--version").splitlines()[0], read("mpirun","--version").splitlines()[0],
            " ".join(FLAGS), "base="+read("git","rev-parse",BASE),
            "2048x2048 96 steps 4x2 1 warmup + 8 measured, trace=nullptr",
            "taskset, OMP_PLACES, OMP_PROC_BIND=close OMP_DYNAMIC=false GOMP_SPINCOUNT=300000"]
    for path in [source,*libs]:
        info.append(f"{path.name} {read('git','hash-object',path)}")
    for mode in STAGES[stage]:
        dest = tmp/mode
        dest.mkdir()
        driver = prepare_sources(dest,stage,mode,contents)
        for path in (driver,dest/"mpi_hybrid.hpp",dest/"adaptive_policy.hpp"):
            info.append(f"{mode} {path.name} {read('git','hash-object',path)}")
        subprocess.run(["mpicxx",*FLAGS,"-I",dest,"-Isrc","-Iinclude",driver,*libs,
                        "-o",dest/"solve"],check=True)
    return "\n".join(info)+"\n"


PAIRED = "ABBA"


def paired(build, root, power):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build/"CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    binary = build/"hybrid_adaptive"
    read("cmake","--build",build,"--target",binary.name)
    identity = binary.stat()
    info = [platform.release(), "power="+power, read("mpirun","--version").splitlines()[0],
            read("mpicxx","--version").splitlines()[0], read("git","hash-object",binary),
            "OMP_DYNAMIC=false OMP_PROC_BIND=close GOMP_SPINCOUNT=300000",
            read("ninja","-C",build,"-t","commands",binary.name).replace(str(Path.cwd()),".")]
    (root/"environment.txt").write_text("\n".join(info)+"\n")
    nx,ny,steps,ranks,team = FOCUS
    for layout in LAYOUTS:
        (root/layout/"raw").mkdir(parents=True)
        (root/layout/"topology.json").write_text(json.dumps(topology())+"\n")
    for i,letter in enumerate(PAIRED):
        for layout in LAYOUTS[i%3:]+LAYOUTS[:i%3]:
            raw = root/layout/"raw"
            cmd = [binary,*map(str,(nx,ny,steps,team)),letter,"cadence-time"]
            rows = guarded(layout,raw)(None,ranks,team,cmd)
            if identity.st_mtime_ns != binary.stat().st_mtime_ns:
                raise ValueError("paired executable changed")
            (raw/f"{i+1}{letter}.csv").write_text(rows)
            print(layout,i+1,letter,flush=True)


def capture(build, root, stage, power):
    root.mkdir(parents=True,exist_ok=False)
    if stage=="paired":
        return paired(build,root,power)
    layouts = LAYOUTS if stage=="confirm" else LAYOUTS[:1]
    nx,ny,steps,ranks,team = FOCUS
    with TemporaryDirectory(dir=build) as tmp:
        binaries = Path(tmp)
        (root/"environment.txt").write_text(compile_modes(build,binaries,stage,power))
        streams = {}
        for layout in layouts:
            folder = root/layout
            raw = folder/"raw"
            raw.mkdir(parents=True)
            (folder/"topology.json").write_text(json.dumps(topology())+"\n")
            streams[layout] = (iter(order(stage,layout)),guarded(layout,raw),raw/"timings.csv")
            with (raw/"timings.csv").open("x",newline="") as f:
                csv.writer(f,lineterminator="\n").writerow(HEADER)
        # Rotate the layout after every complete four-way comparison.
        for b in range(8 if stage=="confirm" else 4):
            for i in range(len(layouts)):
                layout = layouts[(i+b)%len(layouts)]
                jobs, launch, path = streams[layout]
                for _ in range(4):
                    job, mode = next(jobs)
                    cmd = [binaries/mode/"solve", *map(str,(nx,ny,steps,team)), job]
                    rows = list(csv.reader(launch(None,ranks,team,cmd).splitlines()))
                    if len(rows)!=8:
                        raise ValueError("missing timings")
                    with path.open("a",newline="") as f:
                        csv.writer(f,lineterminator="\n").writerows(rows)
                    t = [1000*float(r[2]) for r in rows]
                    print(layout,job,mode,f"median={median(t):.2f} P90={p90(t):.2f}",flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build",type=Path)
    p.add_argument("directory",type=Path)
    p.add_argument("stage",choices=(*STAGES, "paired"))
    p.add_argument("--power",required=True)
    a = p.parse_args()
    capture(a.build,a.directory/a.stage,a.stage,a.power)
