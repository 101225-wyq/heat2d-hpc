"""Balanced launches, one backend per process. Run after material correctness tests."""
import argparse
import csv
from itertools import permutations
import os
from pathlib import Path
import platform
from random import Random
import subprocess
from tempfile import TemporaryDirectory
import time

from mixed_parallel_run import idle_window

BACKENDS = ("serial", "omp", "mpi")
SIZES = (64, 256, 1024)
LAYOUTS = ("aligned", "crossing")
FIELDS = ("batch,block,slot,backend,n,layout,steps,dt,trace,seconds,scatter,wait,setup,"
          "compute,halo,reduce,gather,max_current,max_previous").split(",")


def schedule():
    orders = list(permutations(BACKENDS))
    Random(127).shuffle(orders)
    for batch in (1, 2):
        for idx, backends in enumerate(orders if batch == 1 else orders[::-1]):
            # Matched inputs within a block. Invert the case order on repetition.
            sizes = SIZES if (idx+batch) % 2 else SIZES[::-1]
            layouts = LAYOUTS if (idx//2+batch) % 2 else LAYOUTS[::-1]
            for slot, backend in enumerate(backends, 1):
                yield batch, idx+1, slot, backend, [(n, m) for n in sizes for m in layouts]


def execute(exe, refs, cpus, name, cases):
    cmd = [exe, name, refs, *map(str, cpus), *(f"{n}:{m}" for n, m in cases)]
    env = dict(os.environ, OMP_DYNAMIC="false", OMP_NUM_THREADS="1", OMP_PROC_BIND="false")
    env.pop("OMP_PLACES", None)
    if name == "mpi":
        cmd = ["mpiexec", "--bind-to", "none", "-n", "4", *cmd]
    elif name == "omp":
        env.update(OMP_PLACES=",".join("{"+str(c)+"}" for c in cpus), OMP_NUM_THREADS="4",
                   OMP_PROC_BIND="close", OMP_WAIT_POLICY="active")
    else:
        cmd = ["taskset", "-c", str(cpus[0]), *cmd]
    return subprocess.check_output(cmd, text=True, env=env, stdin=subprocess.DEVNULL, timeout=180)


def run(build, output, cpus):
    if not set(cpus) <= os.sched_getaffinity(0):
        raise ValueError("CPU unavailable")
    siblings = [Path(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list").read_text().strip()
                for c in cpus]
    if len(set(siblings)) != 4:
        raise ValueError("need four distinct cores")
    build = build.resolve()
    exe = build/"material_bench"
    flags = (build/"CMakeCache.txt").read_text().splitlines()
    if "CMAKE_BUILD_TYPE:STRING=Release" not in flags:
        raise ValueError("use a Release build")
    output.mkdir(parents=True)
    with (output/"environment.txt").open("w") as f:
        print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), platform.platform(), file=f)
        print(next(x for x in Path("/proc/cpuinfo").read_text().splitlines() if x.startswith("model name")), file=f)
        print("CPUs", cpus, "SMT siblings", siblings, file=f)
        print("serial first CPU, OMP close/active, MPI --bind-to none + rank pinning", file=f)
        print("DRNR, 4 warmup steps, 48 measured, 48 separate diagnostic, seed 127", file=f)
        for cmd in (["mpiexec", "--version"], ["g++", "--version"], ["cmake", "--version"]):
            print(subprocess.check_output(cmd, text=True).splitlines()[0], file=f)
        print(*(r for r in flags if r.startswith(("CMAKE_BUILD_TYPE:", "CMAKE_CXX_FLAGS:",
                   "CMAKE_CXX_FLAGS_RELEASE:", "HEAT2D_"))), sep="\n", file=f)
    with TemporaryDirectory(dir=build) as refs, (output/"samples.csv").open("w", newline="") as out, \
            (output/"load.csv").open("w", newline="") as load:
        execute(exe, refs, cpus, "ref", [(n, m) for n in SIZES for m in LAYOUTS])
        samples, monitor = [csv.writer(f, lineterminator="\n") for f in (out, load)]
        samples.writerow(FIELDS)
        monitor.writerow(["batch", "block", "slot", "backend", "attempt", "mean_busy", "peak_busy"])
        for batch, block, slot, name, cases in schedule():
            monitor.writerow([batch, block, slot, name, *idle_window(cpus)])
            load.flush()
            rows = list(csv.reader(execute(exe, refs, cpus, name, cases).splitlines()))
            if len(rows) != len(cases)*2:
                raise ValueError("missing samples")
            for i, row in enumerate(rows):
                n, mode = cases[i//2]
                if (len(row)+3 != len(FIELDS) or row[:4] != [name, str(n), mode, "48"] or
                        row[5] != str(i % 2)):
                    raise ValueError(f"unexpected record {row}")
                samples.writerow([batch, block, slot, *row])
            out.flush()
            print(time.strftime("%H:%M:%S"), batch, block, slot, name, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--build", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cpus", type=int, nargs=4, default=[8, 10, 12, 14])
    args = p.parse_args()
    run(args.build, args.out, args.cpus)
