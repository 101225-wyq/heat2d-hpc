"""Check the worked examples in docs/examples.md with Python's standard library."""
import argparse
import csv
from fractions import Fraction
import math
import os
from pathlib import Path
import shutil
from statistics import median
import subprocess

ROOT = Path(__file__).resolve().parents[1]
TOL = 1e-12


def run(*command, threads=1, reject=None):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="false")
    result = subprocess.run(command, env=env, capture_output=True, text=True,
                            stdin=subprocess.DEVNULL, timeout=90)
    if reject:
        if result.returncode <= 0 or reject not in result.stderr:
            raise ValueError(f"expected rejection containing {reject!r}, got {result}")
    elif result.returncode:
        raise RuntimeError(f"{command[0]} exited {result.returncode}\n{result.stderr.strip()}")
    return result.stdout


def rows(text, header, count):
    data = list(csv.reader(text.splitlines()))
    if (len(data) != count+1 or data[0] != header.split(",")
            or any(len(row) != len(data[0]) for row in data[1:])):
        raise ValueError(f"expected {header} and {count} data rows")
    return data[1:]


def pulse(exe):
    result = run(exe, "pulse", "4", "1", "0.0078125")
    for p, (i, j, value) in enumerate(rows(result, "i,j,u", 25)):
        x, y = p % 5, p // 5
        distance = abs(x-2) + abs(y-2)
        expected = 0.5 if not distance else 0.125 if distance == 1 else 0.0
        if (int(i), int(j), float(value)) != (x, y, expected):
            raise ValueError(f"pulse mismatch at ({x}, {y})")
    run(exe, "pulse", "4", "1", "0.02", reject="unstable time step")
    print("Pulse | all 25 values exact | center 0.5 | four neighbors 0.125 | unstable dt rejected")


def two_layer(exe):
    source = ROOT/"examples/two_layer.csv"
    walls = ("D:100", "D:20", "N:0", "N:0")
    limit = float(run(exe, "limit", source, *walls))
    # The highest loss rate occurs at i=4 on the bottom wall.
    if not math.isclose(limit, 1/(200 + 4/(0.175*0.35)), rel_tol=1e-13):
        raise ValueError(f"unexpected two-layer stability limit {limit}")

    # With y-independent material and initial data, insulated y walls reduce
    # this problem to six nodes. Compute the five conductances per unit area
    # directly from the two half spacings, using exact rational arithmetic.
    material = [(1, 4, 32)]*3 + [(4, 1, 8)]*3
    dx, dt = Fraction(1, 5), Fraction(1, 500)
    g = [1/(dx/(2*a[0]) + dx/(2*b[0])) for a, b in zip(material, material[1:])]
    t = [100, 20, 20, 20, 20, 20]
    for _ in range(100):
        flux = [h*(left-right) for h, left, right in zip(g, t, t[1:])]
        t = [100] + [t[i]+dt*((flux[i-1]-flux[i])/dx + material[i][2])/material[i][1]
                     for i in range(1, 5)] + [20]

    text = run(exe, "solve", source, "100", "0.002", *walls)
    peak = 0.0
    for p, row in enumerate(rows(text, "i,j,x,y,k,capacity,source,u", 18)):
        i, j = p % 6, p // 6
        expected = (i, j, i/5, (0, 0.35, 1)[j], *material[i])
        error = abs(float(row[-1])-float(t[i]))
        if tuple(map(float, row[:-1])) != expected or not error <= TOL:
            raise ValueError(f"two-layer mismatch at ({i}, {j})")
        peak = max(peak, error)
    print(f"Two layers | dt limit {limit:.12g} | max error vs rational 1D reference {peak:.3g}")
    print("T(x, 0) | " + " ".join(f"{float(v):.6f}" for v in t))


def parallel(build, launcher):
    args = ("256", "192", "64", "5")
    bench = build/"heat2d_bench"
    ranks = "2"
    commands = (("serial", 1, (bench, "serial")),
                ("OpenMP", 2, (bench, "omp")),
                ("MPI", 1, (launcher, "-n", ranks, build/"heat2d_mpi", "--require-ranks", ranks)))
    print("256 x 192 interior | 64 steps | 5 trials | 2 OpenMP threads or 2 MPI ranks")
    for label, threads, cmd in commands:
        text = run(*cmd, *args, threads=threads)
        samples, errors = [], []
        for k, row in enumerate(rows(text, "repeat,seconds,max_abs_diff", 5), 1):
            index, seconds, error = map(float, row)
            if index != k or not (math.isfinite(seconds) and seconds > 0 and 0 <= error <= TOL):
                raise ValueError(f"invalid {label} timing or serial mismatch in trial {k}")
            samples.append(seconds)
            errors.append(error)
        elapsed = median(samples)
        if label == "serial":
            baseline = elapsed
        print(f"{label:6} | {elapsed*1000:.4f} ms median | {baseline/elapsed:.3f}x | "
              f"max_abs_diff {max(errors):.3g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True, help="CMake binary directory")
    parser.add_argument("--parallel", action="store_true", help="include OpenMP and MPI timings")
    parser.add_argument("--mpiexec", default="mpiexec", help="MPI launcher with -n support")
    options = parser.parse_args()
    directory = options.build.resolve()
    targets = ["heat2d_solve", "heat2d_material"]
    if options.parallel:
        targets.extend(["heat2d_bench", "heat2d_mpi"])
    missing = [name for name in targets
               if not (directory/name).is_file() or not os.access(directory/name, os.X_OK)]
    if missing:
        flags = " with -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON" if options.parallel else ""
        parser.error(f"missing or non-executable targets in {directory}: {', '.join(missing)}. "
                     f"Check --build, configure{flags} and build the targets in docs/examples.md")
    if options.parallel and not shutil.which(options.mpiexec):
        parser.error(f"MPI launcher not found or not executable: {options.mpiexec}. "
                     "Use --mpiexec with the launcher matching the configured MPI library")
    try:
        pulse(directory/"heat2d_solve")
        two_layer(directory/"heat2d_material")
        if options.parallel:
            parallel(directory, options.mpiexec)
    except (OSError, RuntimeError, ValueError, subprocess.TimeoutExpired) as exc:
        parser.error(str(exc))
