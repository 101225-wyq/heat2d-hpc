"""Compare fixed-CPU MPI halo schedules with the same auto256 row kernel."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess

from omp_scale_run import plan, topology
from simd_run import instructions, metadata, output

PROGRAM = "heat2d_mpi_overlap"
NAMES = ("blocking", "immediate", "split", "overlap")
FIELDS = ("n steps p variant profile repeat position rank cpu rows seconds max_s "
          "post_s wait_s compute_s max_abs_diff").split()


def schedule(groups, confirm, focus=False):
    for n, steps, place, cpus in plan(groups, confirm or focus):
        if focus and (n, len(cpus)) != (2048, 16):
            continue
        if place == "spread" and len(cpus) <= 16:
            yield n, steps, cpus


def mpi_run(build, n, steps, cpus):
    cmd = ["mpirun", "--bind-to", "none", "-n", str(len(cpus)), build / PROGRAM,
           str(n), str(steps), *map(str, cpus)]
    data = subprocess.check_output(cmd, text=True, stdin=subprocess.DEVNULL, timeout=300,
                                   env=dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="false"))
    reader = csv.DictReader(data.splitlines())
    rows = list(reader)
    if (reader.fieldnames != FIELDS or len(rows) != 40*len(cpus)
            or any(not 0 <= int(r["rank"]) < len(cpus)
                   or int(r["cpu"]) != cpus[int(r["rank"])] for r in rows)):
        raise ValueError("unexpected MPI records or CPU placement")
    return rows


def kernel_body(sections, name):
    # A branch inside the primary function may refer to its own [clone .cold].
    # Only the symbol header identifies the section being inspected.
    symbol = "<heat2d::detail::" + name + "("
    matches = [s for s in sections if symbol in s.partition("\n")[0]
               and "[clone" not in s.partition("\n")[0]]
    if len(matches) != 1:
        raise ValueError(f"expected one primary definition of {name}, found {len(matches)}")
    return matches[0]


def assembly(build):
    # Check both entry points in the executable itself, including the partial sweep.
    sections = output("objdump", "-dC", build / PROGRAM).split("\n\n")
    lines = list(instructions(build))
    for name in ("auto256", "auto256_rows"):
        body = kernel_body(sections, name)
        found = [s.strip() for s in body.splitlines() if "vmulpd" in s and "ymm" in s]
        if len(found) < 2 or "vfm" in body or "zmm" in body:
            raise ValueError("unexpected instructions: " + name)
        lines.append(PROGRAM + " " + name + "\n" + "\n".join(found))
    return "\n\n".join(lines) + "\n"


def collect(build, dest, power, confirm, focus=False):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build / "CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    output("cmake", "--build", build, "--target", PROGRAM)
    groups = topology()
    runs = list(schedule(groups, confirm, focus))
    code = assembly(build)
    env = metadata(build, groups[0][0], [PROGRAM])
    env = env.replace(f"cpu={groups[0][0]} threads=1 ranks=1", "threads=1 ranks and CPUs in ranks.csv")
    env += (f"host power plan={power}\nconfirm={confirm} focus={focus}\n" + output("mpirun", "--version")
            + "mpirun --bind-to none, one CPU per rank via sched_setaffinity\n")
    dest.mkdir(parents=True, exist_ok=False)
    (dest / "instructions.txt").write_text(code)
    (dest / "siblings.json").write_text(json.dumps(groups) + "\n")
    (dest / "environment.txt").write_text(env)
    with (dest / "ranks.csv").open("x", newline="") as f:
        writer = csv.DictWriter(f, FIELDS, lineterminator="\n")
        writer.writeheader()
        for n, steps, cpus in runs:
            print("N", n, "steps", steps, "ranks", len(cpus), flush=True)
            writer.writerows(mpi_run(build, n, steps, cpus))
            f.flush()
    with (dest / "environment.txt").open("a") as f:
        print("load after=", os.getloadavg(), file=f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("directory", type=Path)
    which = parser.add_mutually_exclusive_group()
    which.add_argument("--confirm", action="store_true", help="twice the steps at 8 and 16 ranks")
    which.add_argument("--focus", action="store_true", help="only the 2048 x 2048, 16-rank, 96-step case")
    parser.add_argument("--power", default="unrecorded")
    args = parser.parse_args()
    collect(args.build, args.directory, args.power, args.confirm, args.focus)
