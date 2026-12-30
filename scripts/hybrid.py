"""Fixed eight-core layout comparison on Linux, Open MPI and GCC/libgomp."""
import argparse
import csv
import math
import os
from pathlib import Path
import platform
from statistics import median
import subprocess
import sys

from omp_scale_run import topology
from simd_run import output

WORK = ((1024, 192), (2048, 48))
LAYOUTS = (("serial", 1, 1), ("omp", 1, 8), ("hybrid", 1, 8), ("hybrid", 2, 4),
           ("hybrid", 4, 2), ("hybrid", 8, 1), ("mpi", 8, 1))
REPEATS = 5
HEADER = "batch n steps backend ranks threads repeat seconds max_abs_diff".split()


def schedule():
    for batch in ("forward", "reverse"):
        for n, steps in WORK:
            for layout in (LAYOUTS if batch == "forward" else reversed(LAYOUTS)):
                yield batch, n, steps, *layout


def launch(cpus, ranks, threads, command, distributed=True):
    # One application context per rank so that each gets its own CPU list.
    cmd = ["mpirun", "--bind-to", "none"] if distributed else []
    env = {k: v for k, v in os.environ.items() if not k.startswith(("OMP_", "GOMP_"))}
    env.update(OMP_DYNAMIC="false", OMP_NUM_THREADS=str(threads), OMP_PROC_BIND="close",
               GOMP_SPINCOUNT="300000")
    expected = []
    for rank in range(ranks):
        team = cpus[rank*threads:(rank+1)*threads]
        if rank:
            cmd.append(":")
        if distributed:
            cmd += ["-n", "1"]
        cmd += ["taskset", "-c", ",".join(map(str, team))]
        if threads > 1:
            places = ",".join(f"{{{cpu}}}" for cpu in team)
            cmd += ["env", f"OMP_PLACES={places}", "OMP_DISPLAY_AFFINITY=true",
                    f"OMP_AFFINITY_FORMAT=r{rank}.t%n=%A"]
            expected += [f"r{rank}.t{t}={cpu}" for t, cpu in enumerate(team)]
        cmd += command
    proc = subprocess.run(cmd, env=env, stdin=subprocess.DEVNULL, text=True, capture_output=True, timeout=120)
    if proc.returncode or sorted(proc.stderr.splitlines()) != sorted(expected):
        raise RuntimeError(f"{command[0]} failed or affinity mismatch: {proc.stderr}")
    return proc.stdout


def measure(build, cpus, n, steps, name, ranks, threads):
    if name == "hybrid":
        cmd = [build / "heat2d_hybrid", "--threads", str(threads)]
    elif name == "mpi":
        cmd = [build / "heat2d_mpi"]
    else:
        cmd = [build / "heat2d_bench", name]
    cmd += list(map(str, [n, n, steps, REPEATS]))
    data = launch(cpus, ranks, threads, cmd, name in ("mpi", "hybrid"))
    rows = list(csv.reader(data.splitlines()))
    if len(rows) != REPEATS + 1 or rows[0] != ["repeat", "seconds", "max_abs_diff"]:
        raise ValueError("unexpected benchmark output")
    return rows[1:]


def collect(build, dest, power):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build / "CMakeCache.txt").read_text().splitlines():
        raise ValueError("build in Release mode first")
    cpus = [g[0] for g in topology()[:8]]
    if len(cpus) != 8:
        raise ValueError("need eight distinct cores")
    programs = ["heat2d_bench", "heat2d_mpi", "heat2d_hybrid"]
    output("cmake", "--build", build, "--target", *programs)
    commands = output("ninja", "-C", build, "-t", "commands", *programs)
    cpu = next(line for line in Path("/proc/cpuinfo").read_text().splitlines()
               if line.startswith("model name"))
    info = [platform.release(), cpu, f"CPUs={cpus} power={power}",
            output("mpirun", "--version").splitlines()[0],
            output(commands.split()[0], "--version").splitlines()[0],
            "taskset per rank, OMP_DYNAMIC=false OMP_PROC_BIND=close explicit places",
            "GOMP_SPINCOUNT=300000, one warmup then five samples per layout per batch",
            f"load before={os.getloadavg()}"]
    info += [line.replace(str(Path.cwd()), ".") for line in commands.splitlines() if " -c " in line]
    dest.mkdir(parents=True, exist_ok=False)
    with (dest / "raw.csv").open("x", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(HEADER)
        for key in schedule():
            print(*key, file=sys.stderr, flush=True)
            for row in measure(build, cpus, *key[1:]):
                writer.writerow([*key, *row])
            f.flush()
    info.append(f"load after={os.getloadavg()}")
    (dest / "environment.txt").write_text("\n".join(info) + "\n")


def summarize(path):
    # Reject dropped/repeated runs and mislabeled layouts, even in offline replay.
    with path.open(newline="") as f:
        rows = csv.reader(f)
        if next(rows, None) != HEADER:
            raise ValueError("invalid header")
        results = []
        for key in schedule():
            times, errors = [], []
            for i in range(1, REPEATS+1):
                row = next(rows, [])
                if len(row) != len(HEADER) or row[:-2] != list(map(str, (*key, i))):
                    raise ValueError(f"missing or incorrect sample {key} {i}")
                elapsed, diff = map(float, row[-2:])
                if not (0 < elapsed < math.inf and 0 <= diff <= 1e-12):
                    raise ValueError("invalid time or numerical difference")
                times.append(1000 * elapsed)
                errors.append(diff)
            results.append((*key, median(times), min(times), max(times), max(errors)))
        if next(rows, None) is not None:
            raise ValueError("unexpected extra sample")
        return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--build", type=Path, help="collect new timings in a fresh directory")
    parser.add_argument("--power", default="unrecorded")
    args = parser.parse_args()
    if args.build:
        collect(args.build, args.directory, args.power)
    table = summarize(args.directory / "raw.csv")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(HEADER[:6] + ["median_ms", "min_ms", "max_ms", "max_abs_diff"])
    out.writerows(table)
