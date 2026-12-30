"""Reproduce the nonuniform two-layer and heat audit from a combined build."""
import argparse
import csv
import os
from pathlib import Path
import re
import subprocess

CASES = ["insulated", "NRRN", "DRNR", "NRDN", "DNDR"]


def run(command, threads, reject=None):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="false")
    result = subprocess.run(command, env=env, stdin=subprocess.DEVNULL, capture_output=True,
                            text=True, timeout=90)
    if reject is not None:
        if not result.returncode or reject not in result.stderr:
            raise RuntimeError(f"unexpected rejection: {command} {result.stderr}")
    elif result.returncode:
        raise RuntimeError(f"{command} failed: {result.stderr}")
    return result


def rows(build):
    counts = []
    heat = [["backend", "workers", "case", "steps", "max_node", "max_slab",
             "max_step", "max_cumulative", "abs_cut_heat"]]
    for backend, sizes in (("omp", (1, 2, 4, 8)), ("mpi", range(1, 6))):
        for n in sizes:
            prefix = ["mpiexec", "-n", str(n)] if backend == "mpi" else []
            result = run([*prefix, build/f"nonuniform_{backend}_tests"], n if not prefix else 1)
            match = re.search(r"workers=(\d+) pairs=(\d+) max_current=(\S+) max_previous=(\S+)",
                              result.stderr)
            if not match or tuple(map(int, match.groups()[:2])) != (n, 1810):
                raise ValueError(f"missing or wrong comparison count: {result.stderr}")
            counts.append([backend, *match.groups()])
            table = list(csv.DictReader(result.stdout.splitlines()))
            if [r["case"] for r in table] != CASES or any(r["steps"] != "200" for r in table):
                raise ValueError("incomplete heat audit")
            heat.extend([backend, n, *(r[key] for key in heat[0][2:])] for r in table)
    return counts, heat


def cli(build):
    # Exact serialization on one build is a stronger, local check in addition
    # to the portable tolerances enforced by the C++ tests.
    serial = [build/"heat2d_nonuniform"]
    omp = [build/"heat2d_nonuniform_omp"]
    mpi = ["mpiexec", "-n", "4", build/"heat2d_nonuniform_mpi"]
    mesh = ["13", "10", "0.67", "-0.38"]
    bc = ["D:40", "R:2:0", "N:4", "R:2:10"]
    limit = ["limit", *mesh, *bc]
    dt = run(serial+limit, 1).stdout.strip()
    tests = [limit, ["verify"]]
    tests += [["uniform", *mesh, str(n), dt, "20", *bc] for n in (0, 1, 2, 17, 64)]
    for args in tests:
        ref = run(serial+args, 1).stdout
        if not ref or run(omp+args, 4).stdout != ref or run(mpi+args, 1).stdout != ref:
            raise RuntimeError(f"inconsistent CLI output: {args}")
    for cmd in (serial, omp, mpi):
        run(cmd+["uniform", *mesh, "1", "1", "20", *bc], 4, "nonuniform limit")
    run(mpi+["uniform", "3", "2", "0", "0", "1", "0.001", "20", *bc], 1,
        "more MPI ranks than physical rows")
    print(f"{len(tests)} CLI cases match serial on 4 threads and 4 ranks. "
          "Unsafe steps and excess ranks rejected.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    build = args.build.resolve()
    counts, heat = rows(build)
    cli(build)
    args.out.mkdir(parents=True, exist_ok=True)
    counts.insert(0, ["backend", "workers", "pairs", "max_current", "max_previous"])
    for name, table in (("consistency", counts), ("balance", heat)):
        with (args.out/f"{name}.csv").open("w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(table)
    print(f"{sum(int(r[2]) for r in counts[1:])} double-buffer comparisons, "
          f"{sum(int(r[3]) for r in heat[1:])} audited steps.")


if __name__ == "__main__":
    main()
