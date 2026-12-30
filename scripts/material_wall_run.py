"""Balanced single-host MPI comparison, fresh slab per 48-step pass."""
import argparse
import csv
from contextlib import ExitStack
import gzip
import hashlib
import os
from pathlib import Path
import platform
from random import Random
import subprocess
from tempfile import TemporaryDirectory
import time

from material_parallel_run import SIZES, LAYOUTS, execute, idle_window

POLICIES = ("compact", "wall", "reuse", "wall-reuse")
ARMS = ("one-compact", "one-wall") + tuple("four-"+mode for mode in POLICIES)
KEY = ["block", "arm", "n", "layout"]
HEADERS = {
    "load": ["block", "slot", "arm", "cpu0", "cpu1", "cpu2", "cpu3", "attempt", "mean", "peak"],
    "samples": KEY + "calls length probe dt seconds max_current max_previous".split(),
    "calls": KEY + ("probe rank call total elapsed hit agree setup compute boundary cpu halo reduce").split(),
}


def schedule():
    # Two Williams squares for six treatments. Every ordered pair appears
    # once as immediate neighbours in each square. Pinned ranks rotate.
    rng = Random(131)
    for batch in range(2):
        names = list(ARMS)
        rng.shuffle(names)
        for row in range(6):
            block = 6*batch+row+1
            sizes = SIZES if (row+batch)%2 == 0 else SIZES[::-1]
            shift = row % 3
            sizes = sizes[shift:]+sizes[:shift]
            layouts = LAYOUTS if (row//3 + batch)%2 else LAYOUTS[::-1]
            cases = [(n, m) for n in sizes for m in layouts]
            for slot, col in enumerate((0, 1, 5, 2, 4, 3), 1):
                yield block, slot, names[(row+col) % 6], (block-1)%4, cases


def wall_count(name):
    return 1 if name.startswith("one-") else 4


def run(build, out, cpus, *, plan=schedule, headers=HEADERS, segments=wall_count, prefix="",
        design="Two balanced squares, seed 131"):
    build = build.resolve()
    exe = build/"material_bench"
    if not set(cpus) <= os.sched_getaffinity(0):
        raise ValueError("invalid CPU set")
    siblings = [Path(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list").read_text().strip()
                for c in cpus]
    if len(set(siblings)) != 4:
        raise ValueError("select four distinct cores")
    flags = (build/"CMakeCache.txt").read_text().splitlines()
    if "CMAKE_BUILD_TYPE:STRING=Release" not in flags:
        raise ValueError("expected Release")
    out.mkdir(parents=True)
    with (out/"environment.txt").open("w") as f:
        print(time.strftime("%Y-%m-%d %H:%M:%S %Z"), platform.platform(), file=f)
        print(next(x for x in Path("/proc/cpuinfo").read_text().splitlines() if x.startswith("model name")), file=f)
        print("CPUs", *cpus, "SMT siblings", *siblings, file=f)
        print("mpiexec --bind-to none -n 4, rank pinning, one thread per process", file=f)
        print(design + ", DRNR, warmup 4, formal 48, diagnostic 48", file=f)
        print("CLOCK_THREAD_CPUTIME_ID for compute CPU, steady clock for rows, MPI_Wtime for elapsed intervals", file=f)
        print("material_bench SHA256", hashlib.sha256(exe.read_bytes()).hexdigest(), file=f)
        for name in ("mpiexec", "g++", "cmake", "python3"):
            print(subprocess.check_output([name, "--version"], text=True).splitlines()[0], file=f)
        print(*(r for r in flags if r.startswith(("CMAKE_BUILD_TYPE:", "CMAKE_CXX_FLAGS:",
                   "CMAKE_CXX_FLAGS_RELEASE:", "HEAT2D_"))), sep="\n", file=f)
    env = dict(os.environ, OMP_DYNAMIC="false", OMP_NUM_THREADS="1", OMP_PROC_BIND="false")
    with TemporaryDirectory(dir=build) as refs, ExitStack() as stack:
        execute(exe, refs, cpus, "ref", [(n, m) for n in SIZES for m in LAYOUTS])
        files = {k: stack.enter_context(gzip.open(out/"calls.csv.gz", "wt", newline="") if k=="calls"
                 else (out/(k+".csv")).open("w", newline="")) for k in headers}
        writers = {k: csv.writer(f, lineterminator="\n") for k, f in files.items()}
        for key, cols in headers.items():
            writers[key].writerow(cols)
        for block, slot, name, shift, cases in plan():
            pins = cpus[shift:]+cpus[:shift]
            writers["load"].writerow([block, slot, name, *pins, *idle_window(pins)])
            cmd = ["mpiexec", "--bind-to", "none", "-n", "4", exe, prefix+name, refs, *map(str, pins),
                   *(f"{n}:{m}" for n, m in cases)]
            output = subprocess.check_output(cmd, text=True, env=env, stdin=subprocess.DEVNULL, timeout=180)
            rows = iter(csv.reader(output.splitlines()))
            for n, mode in cases:
                key = [block, name, n, mode]
                count = segments(name)
                for probe in (0, 1):
                    for rank in range(4):
                        for segment in range(1, count+1):
                            row = next(rows)
                            if row[:3] != ["call", str(rank), str(segment)] or len(row) != len(headers["calls"])-4:
                                raise ValueError(f"call order: {row}")
                            writers["calls"].writerow(key + [probe] + row[1:])
                    row = next(rows)
                    if row[:6] != [name, str(n), mode, str(count), str(48//count), str(probe)] or len(row) != 10:
                        raise ValueError(f"unexpected sample: {row}")
                    writers["samples"].writerow(key + row[3:])
            if next(rows, None) is not None:
                raise ValueError("extra records")
            for f in files.values():
                f.flush()
            print(time.strftime("%H:%M:%S"), block, slot, name, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--build", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cpus", type=int, nargs=4, default=[8, 10, 12, 14])
    args = p.parse_args()
    run(args.build, args.out, args.cpus)
