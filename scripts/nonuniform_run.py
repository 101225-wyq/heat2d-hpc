"""Balanced single-host benchmark. Requires four CMake build directories."""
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
from nonuniform_report import CASES, SIZES, FIELDS, STEPS, report


def plan():
    # Balanced first-order carryover. Every pair of different configurations
    # occurs once as consecutive launches within a block in each batch.
    rng = Random(99)
    for batch in (1, 2):
        labels = list(CASES)
        rng.shuffle(labels)
        offsets = list(range(8))
        rng.shuffle(offsets)
        for block, offset in enumerate(offsets, 1):
            order = [labels[(k+offset) % 8] for k in (0, 1, 7, 2, 6, 3, 5, 4)]
            sizes = SIZES if (batch+block) % 2 else SIZES[::-1]
            yield batch, block, order, sizes


def command(root, reference, cpus, backend, variant, sizes):
    exe = root/variant/"nonuniform_bench"
    cmd = [str(exe), backend, reference, *map(str, cpus), *map(str, sizes)]
    env = dict(os.environ, OMP_DYNAMIC="false", OMP_NUM_THREADS="1")
    if backend == "omp":
        places = ",".join("{"+str(c)+"}" for c in cpus)
        env.update(OMP_NUM_THREADS="4", OMP_PROC_BIND="close", OMP_PLACES=places)
    elif backend == "mpi":
        cmd = ["mpiexec", "--bind-to", "none", "-n", "4", *cmd]
    else:
        cmd = ["taskset", "-c", str(cpus[0]), *cmd]
    return subprocess.check_output(cmd, env=env, stdin=subprocess.DEVNULL,
                                   text=True, timeout=120).splitlines()


def run(root, output, cpus):
    if not set(cpus) <= os.sched_getaffinity(0):
        raise ValueError("inaccessible CPUs")
    siblings = [(Path(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list")
                 .read_text().strip()) for c in cpus]
    if len(set(siblings)) != 4:
        raise ValueError("choose four distinct cores")
    root = root.resolve()
    flags = {}
    for variant in ("base", "packed", "batch", "both"):
        cache = (root/variant/"CMakeCache.txt").read_text().splitlines()
        flags[variant] = [x for x in cache if x.startswith(("CMAKE_BUILD_TYPE:", "CMAKE_CXX_FLAGS:",
                          "CMAKE_CXX_FLAGS_RELEASE:", "HEAT2D_", "CMAKE_CXX_COMPILER:"))]
        for opt, enabled in (("PACKED", variant in ("packed", "both")),
                             ("BATCH", variant in ("batch", "both"))):
            if f"HEAT2D_NONUNIFORM_{opt}:BOOL={'ON' if enabled else 'OFF'}" not in cache:
                raise ValueError(f"{variant} was built with wrong options")
    output.mkdir(parents=True, exist_ok=False)
    with (output/"environment.txt").open("w") as f:
        print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), platform.platform(), file=f)
        print(next(x for x in Path("/proc/cpuinfo").read_text().splitlines()
                   if x.startswith("model name")), file=f)
        print("CPU IDs", cpus, "siblings", siblings, file=f)
        print("serial first CPU, omp close, mpi --bind-to none + per-rank sched_setaffinity", file=f)
        print("DRNR 0.6 -0.4, dt=0.8*limit, warmup 8, trials 3, separate trace 1, seed 99", file=f)
        for cmd in (["mpiexec", "--version"], ["g++", "--version"]):
            print(subprocess.check_output(cmd, text=True).splitlines()[0], file=f)
        for variant, opts in flags.items():
            print(variant, *opts, sep="\n", file=f)
    with TemporaryDirectory(dir=root) as refs, (output/"samples.csv").open("w", newline="") as data, \
            (output/"load.csv").open("w", newline="") as load:
        command(root, refs, cpus, "ref", "base", SIZES)
        writer = csv.writer(data, lineterminator="\n")
        writer.writerow(FIELDS)
        monitor = csv.writer(load, lineterminator="\n")
        monitor.writerow(["batch", "block", "slot", "backend", "variant", "attempt", "mean_busy", "peak_busy"])
        for batch, block, order, sizes in plan():
            for slot, (backend, variant) in enumerate(order, 1):
                monitor.writerow([batch, block, slot, backend, variant, *idle_window(cpus)])
                load.flush()
                result = command(root, refs, cpus, backend, variant, sizes)
                expected = [(n, i) for n in sizes for i in range(1, 5)]
                for (n, i), row in zip(expected, csv.reader(result), strict=True):
                    if (len(row) != 16 or row[:5] != [str(i if i<4 else 1), str(int(i==4)),
                                                       backend, str(n), str(STEPS)]):
                        raise ValueError(f"unexpected benchmark data: {row}")
                    writer.writerow([batch, block, slot, *row[:3], variant, *row[3:]])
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
