"""Balanced four-core serial, OpenMP, MPI and hybrid runs on one Linux host."""
import argparse
import csv
import os
from pathlib import Path
import platform
from random import Random
import subprocess
from tempfile import TemporaryDirectory
import time

from mixed_parallel_run import idle_window
from nonuniform_hybrid_report import CASES, LAYOUTS, SIZES, FIELDS, STEPS, report


def plan():
    # Balanced first-order carryover. Every pair of different configurations
    # occurs once as consecutive launches within a block in each batch.
    rng = Random(101)
    for batch in (1, 2):
        labels = list(CASES)
        rng.shuffle(labels)
        offsets = list(range(6))
        rng.shuffle(offsets)
        for block, offset in enumerate(offsets, 1):
            order = [labels[(k+offset) % 6] for k in (0, 1, 5, 2, 4, 3)]
            sizes = SIZES if (batch+block) % 2 else SIZES[::-1]
            yield batch, block, order, sizes


def command(root, reference, cpus, backend, sizes):
    exe = root/"nonuniform_team_bench"
    cmd = [str(exe), backend, reference, *map(str, cpus), *map(str, sizes)]
    ranks, threads = LAYOUTS.get(backend, (1, 1))
    env = {k: v for k, v in os.environ.items() if not k.startswith(("OMP_", "GOMP_"))}
    env.update(OMP_DYNAMIC="false", OMP_NUM_THREADS=str(threads), OMP_PROC_BIND="false")
    if backend == "omp":
        env.update(OMP_PROC_BIND="close", OMP_PLACES=",".join("{"+str(c)+"}" for c in cpus))
    elif backend == "mpi" or backend.startswith("h"):
        cmd = ["mpiexec", "--bind-to", "none", "-n", str(ranks), *cmd]
    else:
        cmd = ["taskset", "-c", str(cpus[0]), *cmd]
    return subprocess.check_output(cmd, env=env, stdin=subprocess.DEVNULL,
                                   text=True, timeout=120).splitlines()


def configuration(root, cpus, skip=False):
    if not set(cpus) <= os.sched_getaffinity(0):
        raise ValueError("inaccessible CPUs")
    siblings = [(Path(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list")
                 .read_text().strip()) for c in cpus]
    if len(set(siblings)) != 4:
        raise ValueError("choose four distinct cores")
    root = root.resolve()
    cache = (root/"CMakeCache.txt").read_text().splitlines()
    flags = [x for x in cache if x.startswith(("CMAKE_BUILD_TYPE:", "CMAKE_CXX_FLAGS:",
             "CMAKE_CXX_FLAGS_RELEASE:", "HEAT2D_", "CMAKE_CXX_COMPILER:"))]
    for opt in ("CMAKE_BUILD_TYPE:STRING=Release", "HEAT2D_NONUNIFORM_PACKED:BOOL=ON",
                "HEAT2D_NONUNIFORM_BATCH:BOOL=OFF",
                f"HEAT2D_NONUNIFORM_SKIP_SOLO_BARRIERS:BOOL={'ON' if skip else 'OFF'}"):
        if opt not in cache:
            raise ValueError(f"benchmark requires {opt}")
    return flags, siblings


def run(root, output, cpus):
    root = root.resolve()
    flags, siblings = configuration(root, cpus)
    output.mkdir(parents=True, exist_ok=False)
    with (output/"environment.txt").open("w") as f:
        print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), platform.platform(), file=f)
        print(next(x for x in Path("/proc/cpuinfo").read_text().splitlines()
                   if x.startswith("model name")), file=f)
        print("CPU IDs", cpus, "siblings", siblings, file=f)
        print("serial first CPU, omp close, MPI --bind-to none + per-worker sched_setaffinity, rank-major", file=f)
        print("DRNR 0.6 -0.4, dt=0.8*limit, warmup 8, trials 3, separate trace 1, seed 101, default libgomp wait", file=f)
        for cmd in (["mpiexec", "--version"], ["g++", "--version"]):
            print(subprocess.check_output(cmd, text=True).splitlines()[0], file=f)
        print(*flags, sep="\n", file=f)
    with TemporaryDirectory(dir=root) as refs, (output/"samples.csv").open("w", newline="") as data, \
            (output/"load.csv").open("w", newline="") as load:
        command(root, refs, cpus, "ref", SIZES)
        writer = csv.writer(data, lineterminator="\n")
        writer.writerow(FIELDS)
        monitor = csv.writer(load, lineterminator="\n")
        monitor.writerow(["batch", "block", "slot", "backend", "attempt", "mean_busy", "peak_busy"])
        for batch, block, order, sizes in plan():
            for slot, backend in enumerate(order, 1):
                monitor.writerow([batch, block, slot, backend, *idle_window(cpus)])
                load.flush()
                result = command(root, refs, cpus, backend, sizes)
                expected = [(n, i) for n in sizes for i in range(1, 5)]
                for (n, i), row in zip(expected, csv.reader(result), strict=True):
                    if (len(row)+3 != len(FIELDS) or row[:5] != [str(i if i<4 else 1), str(int(i==4)),
                                                            backend, str(n), str(STEPS)]):
                        raise ValueError(f"unexpected benchmark data: {row}")
                    writer.writerow([batch, block, slot, *row])
                data.flush()
            print(time.strftime("%H:%M:%S"), batch, block, flush=True)
    report(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cpus", type=int, nargs=4, default=[0, 2, 4, 6])
    args = parser.parse_args()
    run(args.root, args.output, args.cpus)
