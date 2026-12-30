"""Collect checked strong-scaling samples or rebuild the summary from raw.csv."""
import argparse
import csv
import math
import os
import platform
import shlex
import subprocess
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def capture(*args, **kwargs):
    return subprocess.check_output(args, text=True, stdin=subprocess.DEVNULL, **kwargs).strip()


def build_info(build):
    cache = (build / "CMakeCache.txt").read_text().splitlines()
    if "CMAKE_BUILD_TYPE:STRING=Release" not in cache:
        raise ValueError("use a Release build with Ninja")
    try:
        version = capture("git", "rev-parse", "HEAD")
        if capture("git", "status", "--porcelain", "--", "src", "include", "cmake", "scripts", "CMakeLists.txt"):
            version += "+dirty"
    except (OSError, subprocess.CalledProcessError):
        version = "unknown"
    result = {}
    for target in ("heat2d_bench", "heat2d_mpi"):
        commands = capture("ninja", "-C", build, "-t", "commands", target)
        lines = [shlex.split(line) for line in commands.splitlines() if " -c " in line]
        if not lines:
            raise ValueError(f"no compiler commands for {target}")
        compiler = capture(lines[0][0], "--version").splitlines()[0]
        # Record the target's compiler options without paths to private directories.
        flags = sorted({arg for line in lines for arg in line
                        if arg.startswith(("-O", "-std=", "-D", "-f", "-m", "-g")) and "/" not in arg})
        result[target] = (version, compiler, " ".join(flags))
    return result


def samples(rows, count):
    if count <= 0 or len(rows) != count or [int(r["repeat"]) for r in rows] != list(range(1, count + 1)):
        raise ValueError(f"expected samples numbered 1 to {count}")
    times = [float(r["seconds"]) for r in rows]
    if not all(0 < t < math.inf for t in times):
        raise ValueError("timings must be positive and finite")
    if not all(0 <= float(r["max_abs_diff"]) <= 1e-12 for r in rows):
        raise ValueError("invalid result or maximum absolute difference above 1e-12")
    return times


def run(args):
    info = build_info(args.build)
    args.directory.mkdir(parents=True, exist_ok=True)
    cpu = next(x.split(":", 1)[1].strip() for x in Path("/proc/cpuinfo").read_text().splitlines()
               if x.startswith("model name"))
    config = f"Kernel: {platform.release()}\nCPU: {cpu}\nLogical CPUs: {os.cpu_count()}\n"
    config += f"MPI: {capture('mpirun', '--version').splitlines()[0]}\nLoad before: {os.getloadavg()}\n"
    config += f"Warm-ups per case: 1\nSizes: {args.sizes}\nWorkers: {args.workers}\n"
    config += "Power mode: record manually on host\n"
    with (args.directory / "raw.csv").open("x", newline="") as f:
        envfile = args.directory / "environment.txt"
        envfile.write_text(config)
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow("commit compiler flags backend nx ny steps ranks threads binding cases repeats repeat seconds max_abs_diff".split())
        cases = [("serial", 1), ("column", 1)]
        cases += [(name, p) for name in ("omp", "mpi") for p in args.workers]
        total = len(args.sizes) * len(cases)
        for n in args.sizes:
            for name, p in cases:
                print(f"{n} x {n}  {name}  {p}", flush=True)
                ranks, threads = (p, 1) if name == "mpi" else (1, p)
                env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="false")
                target, binding = "heat2d_bench", "default"
                cmd = [args.build / target, name]
                if name == "omp":
                    env.update(OMP_PLACES="cores", OMP_PROC_BIND="close")
                    binding = "cores/close"
                if name == "mpi":
                    target, binding = "heat2d_mpi", "core"
                    cmd = ["mpirun", "--bind-to", "core", "-n", str(p), args.build / target]
                output = capture(*cmd, *map(str, (n, n, args.steps, args.repeats)), env=env)
                rows = list(csv.DictReader(output.splitlines()))
                samples(rows, args.repeats)
                for r in rows:
                    writer.writerow([*info[target], name, n, n, args.steps, ranks, threads, binding,
                                     total, args.repeats, r["repeat"], r["seconds"], r["max_abs_diff"]])
                f.flush()
    envfile.write_text(config + f"Load after: {os.getloadavg()}\n")


def summarize(directory):
    groups = defaultdict(list)
    with (directory / "raw.csv").open(newline="") as f:
        setups = set()
        for r in csv.DictReader(f):
            setups.add((r["commit"], r["steps"], r["repeats"], int(r["cases"])))
            if r["nx"] != r["ny"] or int(r["nx"]) <= 0 or int(r["steps"]) <= 0 or len(setups) != 1:
                raise ValueError("inconsistent experiment in raw.csv")
            n, p = int(r["nx"]), int(r["threads"]) * int(r["ranks"])
            groups[n, r["backend"], p].append(r)
    if not groups or len(groups) != setups.pop()[-1]:
        raise ValueError("raw.csv has fewer or more groups than planned")
    times = {k: samples(rows, int(rows[0]["repeats"])) for k, rows in groups.items()}
    sizes = sorted({k[0] for k in groups})
    workers = sorted({p for _, name, p in groups if name == "omp"})
    expected = {("serial", 1), ("column", 1)}
    expected.update((name, p) for name in ("omp", "mpi") for p in workers)
    if not workers or set(times) != {(n, name, p) for n in sizes for name, p in expected}:
        raise ValueError("incomplete benchmark")
    fig, axes = plt.subplots(1, len(sizes), figsize=(5 * len(sizes), 4), layout="constrained", squeeze=False)
    for ax, n in zip(axes[0], sizes):
        base = median(times[n, "serial", 1])
        for name, label, color in [("omp", "OpenMP", "#06736e"), ("mpi", "MPI", "#b6551e")]:
            values = [times[n, name, p] for p in workers]
            ax.plot(workers, [base / median(v) for v in values], "o-", label=label, color=color)
            ax.fill_between(workers, [base / max(v) for v in values], [base / min(v) for v in values],
                            alpha=0.18, color=color)
        ax.axhline(1, ls="--", color="gray", lw=1)
        ax.set(title=f"{n} × {n} interior points", xlabel="Threads or ranks", ylabel="Speedup vs serial",
               xticks=workers, ylim=(0, None))
        ax.legend(frameon=False)
        ax.grid(alpha=0.2)
    fig.suptitle("Strong scaling    /    Speedup from median time and range", weight="bold")
    fig.savefig(directory / "scaling.png", dpi=180)
    plt.close(fig)
    with (directory / "summary.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow("backend nx ny steps workers repeats median_s min_s max_s updates_per_s speedup efficiency".split())
        for (n, name, p), values in times.items():
            steps = int(groups[n, name, p][0]["steps"])
            t = median(values)
            speedup = median(times[n, "serial", 1]) / t
            writer.writerow([name, n, n, steps, p, len(values), t, min(values), max(values),
                             n * n * steps / t, speedup, speedup / p])


def positive(s):
    if int(s) <= 0:
        raise argparse.ArgumentTypeError("expected positive integer")
    return int(s)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    collect = commands.add_parser("run")
    collect.add_argument("build", type=Path)
    collect.add_argument("directory", type=Path)
    collect.add_argument("--sizes", type=positive, nargs="+", default=[1024, 2048])
    collect.add_argument("--steps", type=positive, default=50)
    collect.add_argument("--workers", type=positive, nargs="+", default=[1, 2, 4, 8, 16])
    collect.add_argument("--repeats", type=positive, default=5)
    commands.add_parser("plot").add_argument("directory", type=Path)
    args = parser.parse_args()
    try:
        if args.action == "run":
            if len(set(args.sizes)) != len(args.sizes) or len(set(args.workers)) != len(args.workers):
                parser.error("duplicate sizes or workers")
            if max(args.workers) > min(args.sizes):
                parser.error("MPI requires at least one interior row per rank")
            run(args)
        summarize(args.directory)
    except (KeyError, TypeError, ValueError, OSError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))
