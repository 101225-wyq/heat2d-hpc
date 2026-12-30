"""Eight distinct cores. A block visits four team shapes in balanced order."""
import argparse
import csv
from math import isfinite
import os
from pathlib import Path
import platform
import subprocess
import time

from mixed_parallel_run import idle_window

NODES = (256, 1024)  # intervals, N+1 physical nodes
LAYOUTS = ("DDDD", "NNNN", "RRRR", "DRNR", "RNDR")
RANKS = (1, 2, 4, 8)
RECORDS = "block position slot ranks threads N steps layout profile_first advance_s total_s profile_s max_current max_previous profile_current profile_previous".split()
WORKERS = "block ranks N layout rank thread cpu first rows exchange_s compute_s halo_wait_s step_wait_s".split()
JOBS = "block position ranks threads attempt mean_busy peak_busy job_s".split()


def plan():
    # Each shape occurs three times at every position. Over four blocks,
    # each ordered pair of neighboring shapes occurs once.
    for i in range(12):
        ranks = [RANKS[(i+j) % 4] for j in (0, 1, 3, 2)]
        sizes = NODES if i%2 == 0 else NODES[::-1]
        offset = (i//2) % 5
        layouts = LAYOUTS[offset:]+LAYOUTS[:offset]
        if i%2:
            layouts = layouts[::-1]
        cases = [(n, name) for n in sizes for name in layouts]
        yield i+1, ranks, (i+i//2)%2, cases


def validate_cpus(cpus):
    if len(set(cpus)) != 8 or not set(cpus) <= os.sched_getaffinity(0):
        raise ValueError("need eight available CPUs")
    siblings = [(Path(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list")
                 .read_text().strip()) for c in cpus]
    if len(set(siblings)) != 8:
        raise ValueError("use distinct cores")
    return siblings


def launch(binary, cpus, ranks, profile_first, cases):
    cmd = ["mpirun", "-n", str(ranks), "--bind-to", "none", str(binary), str(profile_first),
           *map(str, cpus), *(f"{n}:{name}" for n, name in cases)]
    env = dict(os.environ, OMP_NUM_THREADS=str(8//ranks), OMP_DYNAMIC="FALSE",
               OMP_PROC_BIND="FALSE", OMP_WAIT_POLICY="ACTIVE")
    start = time.monotonic()
    output = subprocess.check_output(cmd, env=env, text=True, timeout=180, stdin=subprocess.DEVNULL)
    elapsed = time.monotonic()-start
    return list(csv.reader(output.splitlines())), elapsed


def prepare(build, directory, cpus):
    siblings = validate_cpus(cpus)
    binary = build.resolve()/"mixed_hybrid_bench"
    if not binary.is_file():
        raise ValueError("build the Linux mixed_hybrid_bench target first")
    flags = (build/"CMakeCache.txt").read_text().splitlines()
    directory.mkdir(parents=True, exist_ok=False)
    with (directory/"environment.txt").open("w") as log:
        print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), platform.platform(), file=log)
        print(next(x for x in Path("/proc/cpuinfo").read_text().splitlines()
                   if x.startswith("model name")), file=log)
        print("CPUs", cpus, "siblings", siblings, file=log)
        print("mpirun --bind-to none; per-worker sched_setaffinity; OMP_WAIT_POLICY=ACTIVE", file=log)
        print("8 warmup steps, 96 timed steps, 96 independent diagnostic steps; reset from the same seed", file=log)
        for flag in flags:
            if flag.startswith(("CMAKE_BUILD_TYPE:", "CMAKE_CXX_FLAGS:", "CMAKE_CXX_FLAGS_RELEASE:",
                                "HEAT2D_", "CMAKE_CXX_COMPILER:")):
                print(flag, file=log)
        for cmd in (["mpirun", "--version"], ["g++", "--version"]):
            print(subprocess.check_output(cmd, text=True).splitlines()[0], file=log)
    return binary


def run(build, directory, cpus):
    binary = prepare(build, directory, cpus)
    with ((directory/"records.csv").open("w", newline="") as raw,
          (directory/"workers.csv").open("w", newline="") as data,
          (directory/"jobs.csv").open("w", newline="") as log):
        records, workers, jobs = [csv.writer(f, lineterminator="\n") for f in (raw, data, log)]
        records.writerow(RECORDS)
        workers.writerow(WORKERS)
        jobs.writerow(JOBS)
        for block, order, profile_first, cases in plan():
            for pos, p in enumerate(order, 1):
                gate = idle_window(cpus)
                lines, elapsed = launch(binary, cpus, p, profile_first, cases)
                if len(lines) != len(cases)*9:
                    raise ValueError("incomplete MPI job")
                for slot, (n, label) in enumerate(cases, 1):
                    start = 9*(slot-1)
                    case = lines[start]
                    if (case[:7] != ["case", str(p), str(8//p), str(n), "96", label, str(profile_first)]
                            or len(case) != 14 or not all(isfinite(float(x)) for x in case[7:])
                            or not all(0 <= float(x) <= 1e-12 for x in case[10:])):
                        raise ValueError(f"bad case {case}")
                    records.writerow([block, pos, slot, *case[1:]])
                    for i, row in enumerate(lines[start+1:start+9]):
                        rank, thread = divmod(i, 8//p)
                        if row[:4] != ["worker", str(rank), str(thread), str(cpus[i])] or len(row) != 10:
                            raise ValueError(f"incorrect placement {row}")
                        workers.writerow([block, p, n, label, *row[1:]])
                jobs.writerow([block, pos, p, 8//p, *gate, elapsed])
                for file in (raw, data, log):
                    file.flush()
            print(f"block {block}/12 {order}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cpus", type=int, nargs=8, default=list(range(0,16,2)))
    options = parser.parse_args()
    run(options.build, options.output, options.cpus)
