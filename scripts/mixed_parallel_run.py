"""Single-host Linux campaign. Use a new output directory for every run."""
import argparse
import csv
import itertools
import os
from pathlib import Path
import platform
import random
import subprocess
import time

from mixed_parallel_report import BACKENDS, HEADER, LAYOUTS, SIZES, STEPS, report


def plan(blocks):
    rng = random.Random(61)
    orders = list(itertools.permutations(BACKENDS))*(blocks//6)
    rng.shuffle(orders)
    for i, order in enumerate(orders):
        # Match order within a block. Balance size order and rotate the
        # starting layout for each pair of opposite size orders.
        layouts = LAYOUTS
        shift = (i//2) % len(layouts)
        layouts = layouts[shift:]+layouts[:shift]
        sizes = SIZES if i%2 == 0 else SIZES[::-1]
        yield i+1, order, [f"{n}:{label}" for n in sizes for label in layouts]


def activity(cpus):
    stats = {}
    for line in Path("/proc/stat").read_text().splitlines():
        fields = line.split()
        if fields[0] in {f"cpu{c}" for c in cpus}:
            times = list(map(int, fields[1:9]))
            stats[fields[0]] = sum(times), times[3]+times[4]
    if len(stats) != len(cpus):
        raise RuntimeError("missing /proc/stat CPU")
    return stats


def idle_window(cpus):
    for attempt in range(1, 31):
        a = activity(cpus)
        time.sleep(.4)
        b = activity(cpus)
        busy = [1-(b[c][1]-a[c][1])/max(1, b[c][0]-a[c][0]) for c in a]
        mean, high = sum(busy)/len(busy), max(busy)
        if mean <= .05 and high <= .25:
            return attempt, mean, high
    raise RuntimeError("selected CPUs stayed busy, no samples discarded")


def run(build, output, cpus, blocks):
    if len(set(cpus)) != 4 or not set(cpus) <= os.sched_getaffinity(0):
        raise ValueError("need four distinct accessible CPUs")
    siblings = [(Path(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list")
                 .read_text().strip()) for c in cpus]
    if len(set(siblings)) != 4:
        raise ValueError("choose one logical CPU per core")
    binary = build.resolve()/"mixed_bench"
    if not binary.is_file():
        raise ValueError("build mixed_bench with MPI and OpenMP first")
    flags = (build/"CMakeCache.txt").read_text().splitlines()
    output.mkdir(parents=True, exist_ok=False)
    with (output/"environment.txt").open("w") as log:
        print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), platform.platform(), file=log)
        print(next(x for x in Path("/proc/cpuinfo").read_text().splitlines()
                   if x.startswith("model name")), file=log)
        print("CPUs", cpus, "siblings", siblings, file=log)
        print("serial first CPU; OpenMP places close; MPI --bind-to none + sched_setaffinity", file=log)
        print("seed 61; warmup 8 steps per case; new initial field; MPI maximum rank time", file=log)
        for flag in flags:
            if flag.startswith(("CMAKE_BUILD_TYPE:", "CMAKE_CXX_FLAGS:", "CMAKE_CXX_FLAGS_RELEASE:",
                                "HEAT2D_", "CMAKE_CXX_COMPILER:")):
                print(flag, file=log)
        for cmd in (["mpirun", "--version"], ["g++", "--version"]):
            print(subprocess.check_output(cmd, text=True).splitlines()[0], file=log)
    records = output/"records.csv"
    with records.open("w", newline="") as data, (output/"load.csv").open("w", newline="") as load:
        writer = csv.writer(data, lineterminator="\n")
        writer.writerow(HEADER)
        monitor = csv.writer(load, lineterminator="\n")
        monitor.writerow(["block", "position", "backend", "attempt", "mean_busy", "peak_busy"])
        for block, order, cases in plan(blocks):
            for position, backend in enumerate(order, 1):
                cmd = [str(binary), backend, *map(str, cpus), *cases]
                env = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE")
                if backend == "serial":
                    cmd = ["taskset", "-c", str(cpus[0]), *cmd]
                elif backend == "openmp":
                    places = ",".join("{"+str(cpu)+"}" for cpu in cpus)
                    env.update(OMP_NUM_THREADS="4", OMP_PROC_BIND="close", OMP_PLACES=places)
                else:
                    cmd = ["mpirun", "--bind-to", "none", "-n", "4", *cmd]
                monitor.writerow([block, position, backend, *idle_window(cpus)])
                load.flush()
                rows = subprocess.check_output(cmd, env=env, text=True, timeout=120).splitlines()
                for case, row in zip(cases, csv.reader(rows), strict=True):
                    if (len(row) != 8 or row[0] != backend or f"{row[2]}:{row[4]}" != case
                            or int(row[1]) != (1 if backend == "serial" else 4)
                            or int(row[3]) != STEPS):
                        raise ValueError("unexpected result or case order")
                    writer.writerow([block, position, *row])
                data.flush()
            print(f"block {block}/{blocks} {order}", flush=True)
    report(records, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cpus", type=int, nargs=4, default=[0, 2, 4, 6])
    parser.add_argument("--blocks", type=int, choices=[6, 12], default=12)
    args = parser.parse_args()
    run(args.build, args.output, args.cpus, args.blocks)
