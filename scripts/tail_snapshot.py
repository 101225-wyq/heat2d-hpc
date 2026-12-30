"""Compare trace-free adaptive builds. Use DIRECTORY --build build-hybrid to capture, DIRECTORY to replay."""
import argparse
import csv
import json
from math import isfinite
from pathlib import Path
from statistics import median, quantiles
import subprocess
import sys
from tempfile import TemporaryDirectory

from hybrid import topology
from jitter_report import check_load
from stability_run import FOCUS, PLACEMENTS, guarded, mad

BASE = "53f616b"
ORDER = ("AB", "BA", "BA", "AB")
JOBS = [f"{i}{mode}" for i, order in enumerate(ORDER, 1) for mode in order]
HEADER = "batch repeat seconds current_diff previous_diff".split()
FLAGS = "-O3 -DNDEBUG -std=c++17 -fopenmp -ffp-contract=off".split()


def compile_both(build, tmp, power, layout, base):
    def read(*cmd):
        return subprocess.check_output(cmd, text=True).strip()

    source = Path("tools/tail_snapshot.cpp")
    libs = [build/"libdiffusion.a", build/"libgrid.a"]
    info = [f"A={read('git', 'rev-parse', base)} B=working tree", " ".join(FLAGS),
            read("mpicxx", "--version").splitlines()[0], read("mpirun", "--version").splitlines()[0],
            f"power={power} placement={layout} GOMP_SPINCOUNT=300000 OMP_PROC_BIND=close",
            "2048x2048 96 steps 4x2 adaptive trace=nullptr 1 warmup + 8 timed per job"]
    for path in [source, *libs]:
        info.append(f"{path.name} {read('git', 'hash-object', path)}")
    # Copy only these headers to select the two snapshots. The driver, public
    # headers and both static libraries must have the same meaning for both.
    subprocess.run(["git", "diff", "--quiet", base, "--", "include", "src",
                    ":(exclude)src/mpi_hybrid.hpp", ":(exclude)src/adaptive_policy.hpp"], check=True)
    for mode in "AB":
        headers = tmp/mode
        headers.mkdir()
        for name in ("mpi_hybrid.hpp", "adaptive_policy.hpp"):
            path = Path("src")/name
            content = (subprocess.check_output(["git", "show", f"{base}:{path}"])
                       if mode == "A" else path.read_bytes())
            target = headers/name
            target.write_bytes(content)
            info.append(f"{mode} {name} {read('git', 'hash-object', target)}")
        subprocess.run(["mpicxx", *FLAGS, "-I", headers, "-Isrc", "-Iinclude", source, *libs,
                        "-o", tmp/f"solve-{mode}"], check=True)
    return "\n".join(info) + "\n"


def collect(root, build, power, layout, base=BASE):
    root.mkdir(parents=True, exist_ok=True)
    if any(root.iterdir()):
        raise ValueError("use an empty output directory")
    raw = root/"raw"
    raw.mkdir()
    (root/"topology.json").write_text(json.dumps(topology()) + "\n")
    nx, ny, steps, ranks, team = FOCUS
    launch = guarded(layout, raw)
    with TemporaryDirectory(dir=build) as temporary:
        tmp = Path(temporary)
        (root/"environment.txt").write_text(compile_both(build, tmp, power, layout, base))
        with (raw/"timings.csv").open("x", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(HEADER)
            for job in JOBS:
                print("snapshot", job, file=sys.stderr, flush=True)
                cmd = [tmp/f"solve-{job[1]}", *map(str, (nx, ny, steps, team)), job]
                writer.writerows(csv.reader(launch(None, ranks, team, cmd).splitlines()))
                stream.flush()


def report(root):
    raw = root/"raw"
    metadata = (root/"environment.txt").read_text()
    layout, = [name for name in PLACEMENTS if f"placement={name} " in metadata]
    loads = check_load(raw, layout, [("time", j, *FOCUS) for j in JOBS])
    times = {"A": [], "B": []}
    with (raw/"timings.csv").open(newline="") as stream:
        rows = csv.reader(stream)
        if next(rows, []) != HEADER:
            raise ValueError("invalid header")
        for job, load in zip(JOBS, loads, strict=True):
            for repeat in range(1, 9):
                row = next(rows, [])
                if len(row) != len(HEADER) or row[:2] != [job, str(repeat)]:
                    raise ValueError(f"missing or invalid round {job} {repeat}")
                t, current, previous = map(float, row[2:])
                if not (isfinite(t) and 0 < t <= load["duration"]
                        and 0 <= current <= 1e-12 and 0 <= previous <= 1e-12):
                    raise ValueError("invalid clock or serial comparison")
                times[job[1]].append((1000*t, current, previous))
        if next(rows, None) is not None:
            raise ValueError("unexpected extra round")

    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("batch mode n median_ms p90_ms mad_ratio current_diff previous_diff".split())
    for batch in range(5):
        for mode, samples in times.items():
            block = samples[8*(batch-1):8*batch] if batch else samples
            values, curr, prev = zip(*block)
            p90 = quantiles(values, n=10, method="inclusive")[-1]
            out.writerow([batch or "all", mode, len(block), median(values), p90, mad(values),
                          max(curr), max(prev)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--build", type=Path)
    parser.add_argument("--power", default="unrecorded")
    parser.add_argument("--layout", choices=PLACEMENTS, default="spread")
    parser.add_argument("--base", choices=[BASE,"36a160a"], default=BASE)
    args = parser.parse_args()
    if args.build:
        collect(args.directory, args.build, args.power, args.layout, args.base)
    report(args.directory)
