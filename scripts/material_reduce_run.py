"""Four MPI policies, matched CPU placement per block, one process launch per policy."""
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

from material_parallel_run import SIZES, LAYOUTS, FIELDS, execute, idle_window

POLICIES = ("base", "batch", "compact", "both")
KEY = ["block", "policy", "n", "layout"]
HEADERS = {
    "load": ["block", "slot", "policy", "cpu0", "cpu1", "cpu2", "cpu3", "attempt", "mean", "peak"],
    "samples": KEY + FIELDS[6:],
    "ranks": KEY + "rank seconds scatter gather setup compute wait halo reduce checkpoint".split(),
    "steps": KEY + "rank step begin_ns ready_ns computed_ns end_ns".split(),
}


def schedule():
    # Three balanced squares. Within each square each policy is in each
    # position once and follows each other policy exactly once.
    rng = Random(129)
    for batch in range(3):
        names = list(POLICIES)
        rng.shuffle(names)
        for row in range(4):
            block = 4*batch+row+1
            sizes = SIZES if block % 2 else SIZES[::-1]
            shift = block//2 % 3
            sizes = sizes[shift:] + sizes[:shift]
            layouts = LAYOUTS if (row//2 + batch) % 2 else LAYOUTS[::-1]
            cases = [(n, m) for n in sizes for m in layouts]
            for slot, col in enumerate((0, 1, 3, 2), 1):
                yield block, slot, names[(row+col) % 4], row, cases


def run(build, out, cpus):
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
        print("Balanced squares, seed 129, DRNR, warmup 4, formal 48, diagnostic 48", file=f)
        print("Linux shared steady clock ticks in ns, MPI_Wtime for local elapsed intervals", file=f)
        print("material_bench SHA256", hashlib.sha256(exe.read_bytes()).hexdigest(), file=f)
        for name in ("mpiexec", "g++", "cmake", "python3"):
            print(subprocess.check_output([name, "--version"], text=True).splitlines()[0], file=f)
        print(*(r for r in flags if r.startswith(("CMAKE_BUILD_TYPE:", "CMAKE_CXX_FLAGS:",
                   "CMAKE_CXX_FLAGS_RELEASE:", "HEAT2D_"))), sep="\n", file=f)
    env = dict(os.environ, OMP_DYNAMIC="false", OMP_NUM_THREADS="1", OMP_PROC_BIND="false")
    with TemporaryDirectory(dir=build) as refs, ExitStack() as stack:
        execute(exe, refs, cpus, "ref", [(n, m) for n in SIZES for m in LAYOUTS])
        files = {k: stack.enter_context(gzip.open(out/"steps.csv.gz", "wt", newline="") if k=="steps"
                 else (out/(k+".csv")).open("w", newline="")) for k in HEADERS}
        writers = {k: csv.writer(f, lineterminator="\n") for k, f in files.items()}
        for key, cols in HEADERS.items():
            writers[key].writerow(cols)
        for block, slot, name, shift, cases in schedule():
            pins = cpus[shift:]+cpus[:shift]
            writers["load"].writerow([block, slot, name, *pins, *idle_window(pins)])
            cmd = ["mpiexec", "--bind-to", "none", "-n", "4", exe, name, refs, *map(str, pins),
                   *(f"{n}:{m}" for n, m in cases)]
            output = subprocess.check_output(cmd, text=True, env=env, stdin=subprocess.DEVNULL, timeout=180)
            rows = iter(csv.reader(output.splitlines()))
            for n, mode in cases:
                key = [block, name, n, mode]
                for trace in (0, 1):
                    if trace:
                        for p in range(4):
                            row = next(rows)
                            if row[:2] != ["rank", str(p)] or len(row) != 11:
                                raise ValueError("rank order")
                            writers["ranks"].writerow(key + row[1:])
                            for t in range(1, 49):
                                row = next(rows)
                                if row[:3] != ["step", str(p), str(t)] or len(row) != 7:
                                    raise ValueError("step order")
                                writers["steps"].writerow(key + row[1:])
                    row = next(rows)
                    if (row[:4] != [name, str(n), mode, "48"] or row[5] != str(trace)
                            or len(row) != len(FIELDS)-3):
                        raise ValueError("unexpected sample")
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
