"""Capture full-rank Linux diagnostics or clean clocks in independent MPI jobs."""
import argparse
import json
from pathlib import Path
import platform
import subprocess

from hybrid import topology
from stability_run import FOCUS, guarded

SOLVE = "rep seconds current_diff previous_diff".split()
MPI = "rep rank calls pmpi late longest peak_gap".split()
THREAD = ("rep rank tid elapsed cpu window run voluntary involuntary minor major compute "
          "wait bulk edge exchange rows shift probe_mpi primary worker blocks enabled running "
          "cycles instructions refs misses").split()
SPLIT = "rep rank blocks before after primary worker exchange".split()
MODES = ("adaptive-v3.3", "nonnegative", "feedback", "periodic")
# Each mode occupies every position once and follows every other mode once.
LATIN = ("ABDC","BCAD","CDBA","DACB")


def jobs(stage):
    if stage == "survey":
        for i in range(1,7):
            yield f"d{i}", "diag", "adaptive-v3.3", 12
            if i%2 == 0:
                yield f"t{i}", "time", "adaptive-v3.3", 12
    elif stage == "screen":
        for i, order in enumerate(LATIN, 1):
            for letter in order:
                yield f"t{i}{letter}", "time", MODES[ord(letter)-65], 8
        for i, order in enumerate(("ACDB","BDCA"), 1):
            for letter in order:
                yield f"d{i}{letter}", "diag", MODES[ord(letter)-65], 8
    elif stage == "confirm":
        for i, order in enumerate(("AD","DA","DA","AD"), 1):
            for letter in order:
                yield f"d{i}{letter}", "diag", MODES[ord(letter)-65], 8
    else:
        raise ValueError(stage)


def capture(build, root, stage, power):
    def output(*args):
        return subprocess.check_output(args, text=True).strip()
    binary = build/"hybrid_rounds"
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build/"CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    output("cmake", "--build", build, "--target", binary.name)
    identity = binary.stat()
    root.mkdir(parents=True, exist_ok=False)
    (root/"topology.json").write_text(json.dumps(topology())+"\n")
    commands = output("ninja","-C",build,"-t","commands",binary.name)
    metadata = [platform.release(), output("mpicxx","--version").splitlines()[0],
                output("mpirun","--version").splitlines()[0], "power="+power,
                next(x for x in Path("/proc/cpuinfo").read_text().splitlines() if "model name" in x),
                "sched_schedstats="+Path("/proc/sys/kernel/sched_schedstats").read_text().strip(),
                "OMP_DYNAMIC=false OMP_PROC_BIND=close GOMP_SPINCOUNT=300000",
                "Linux taskset spread, explicit OMP_PLACES, Open MPI --bind-to none, one warmup per job",
                output("git","hash-object",binary), commands.replace(str(Path.cwd()),".")]
    (root/"environment.txt").write_text("\n".join(metadata)+"\n")
    folder = root/"raw"
    folder.mkdir()
    launch = guarded("spread",folder)
    nx,ny,steps,ranks,team = FOCUS
    for name, phase, mode, repeats in jobs(stage):
        print(name, phase, mode, repeats, flush=True)
        cmd = [binary, *map(str,(nx,ny,steps,team)), name, str(repeats), phase, mode]
        rows = launch(None,ranks,team,cmd)
        if binary.stat().st_mtime_ns != identity.st_mtime_ns:
            raise ValueError("binary changed during capture")
        (folder/(name+".csv")).write_text(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("stage",choices=["survey","screen","confirm"])
    parser.add_argument("--power",default="unrecorded")
    args = parser.parse_args()
    capture(args.build,args.output,args.stage,args.power)
