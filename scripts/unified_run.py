"""Matched serial, OpenMP and MPI trials. Only use one set of CPUs at a time."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess

from omp_scale_run import PROGRAM, FIELDS, assembly, plan, run, topology
from simd_run import metadata, output

MPI_PROGRAM = "heat2d_mpi_scale"
MPI_FIELDS = ("n steps p variant repeat position rank cpu rows iterations seconds max_s "
              "exchange_s compute_s max_abs_diff").split()
MPI_NAMES = ("mpi", "mpi_simd", "profile", "halo")


def schedule(groups, confirm=False):
    for n, steps, place, cpus in plan(groups, confirm):
        if place == "close" or len(cpus) > 16:
            continue
        if place == "serial":
            yield "serial", n, steps, cpus
        else:
            # Alternate which runtime goes first, then reverse for confirmation.
            omp_first = (len(cpus).bit_length() + n//1024 + confirm) % 2
            for kind in (("omp", "mpi") if omp_first else ("mpi", "omp")):
                yield kind, n, steps, cpus


def mpi_run(build, n, steps, cpus):
    cmd = ["mpirun", "--bind-to", "none", "-n", str(len(cpus)), build / MPI_PROGRAM,
           str(n), str(steps), *map(str, cpus)]
    data = subprocess.check_output(cmd, text=True, stdin=subprocess.DEVNULL, timeout=180,
                                   env=dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="false"))
    reader = csv.DictReader(data.splitlines())
    rows = list(reader)
    if (reader.fieldnames != MPI_FIELDS or len(rows) != 20*len(cpus)
            or any(int(r["cpu"]) != cpus[int(r["rank"])] for r in rows)):
        raise ValueError("unexpected MPI records or affinity")
    return rows


def collect(build, dest, power, confirm):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build / "CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    programs = [PROGRAM, MPI_PROGRAM]
    output("cmake", "--build", build, "--target", *programs)
    groups = topology()
    runs = list(schedule(groups, confirm))
    env = metadata(build, groups[0][0], programs)
    env = env.replace(f"cpu={groups[0][0]} threads=1 ranks=1",
                      "serial and OpenMP: 1 rank; MPI: 1 worker per rank; CPUs in CSV")
    env += (f"host power plan={power}\nconfirm={confirm}\n" + output("mpirun", "--version")
            + "mpirun --bind-to none; each MPI worker sets its own singleton affinity\n"
              "OMP_DYNAMIC=false OMP_PROC_BIND=close OMP_PLACES=explicit GOMP_SPINCOUNT=300000\n")
    code = assembly(build)
    # The actual MPI executable must link both direct, single-step kernels.
    symbols = output("nm", "-C", build / MPI_PROGRAM)
    for name in ("heat2d::advance(", "heat2d::detail::auto256("):
        if name not in symbols:
            raise ValueError("missing MPI kernel " + name)
    dest.mkdir(parents=True, exist_ok=False)
    (dest / "instructions.txt").write_text(code)
    (dest / "siblings.json").write_text(json.dumps(groups) + "\n")
    (dest / "environment.txt").write_text(env)
    with (dest / "local.csv").open("x", newline="") as f, (dest / "ranks.csv").open("x", newline="") as g:
        local = csv.DictWriter(f, FIELDS, lineterminator="\n")
        ranks = csv.DictWriter(g, MPI_FIELDS, lineterminator="\n")
        local.writeheader()
        ranks.writeheader()
        for kind, n, steps, cpus in runs:
            print(kind, n, steps, len(cpus), flush=True)
            if kind == "mpi":
                ranks.writerows(mpi_run(build, n, steps, cpus))
                g.flush()
            else:
                local.writerows(run(build, n, steps, kind, cpus))
                f.flush()
    with (dest / "environment.txt").open("a") as f:
        print("load after=", os.getloadavg(), file=f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--confirm", action="store_true")
    parser.add_argument("--power", default="unrecorded")
    args = parser.parse_args()
    collect(args.build, args.directory, args.power, args.confirm)
