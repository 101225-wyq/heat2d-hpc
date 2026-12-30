"""Collect rank timings for matched hybrid schedules and independent controls."""
import argparse
import csv
import os
from pathlib import Path
import platform

from hybrid import launch, topology
from simd_run import output

WORK = ((256, 1536), (1024, 192), (2048, 48), (3072, 24))
MODES = ("baseline", "split", "overlap")
NAMES = (*MODES, *("p_"+name for name in MODES), "stream", "halo", "barrier")
FIELDS = ("repeat position variant iterations rank seconds max_s exchange_s "
          "ready_s compute_s finish_s max_abs_diff").split()
HEADER = "batch n steps ranks threads".split() + FIELDS


def schedule():
    jobs = [(n, s, p, t) for n, s in WORK for p, t in [(2, 4), (4, 2)]]
    jobs += [(3072, 24, 1, t) for t in (1, 2, 4, 8)]
    for batch in ("forward", "reverse"):
        for job in (jobs if batch == "forward" else reversed(jobs)):
            yield batch, *job


def collect(build, dest, power):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build / "CMakeCache.txt").read_text().splitlines():
        raise ValueError("use Release")
    binary = "hybrid_diagnose"
    output("cmake", "--build", build, "--target", binary)
    commands = output("ninja", "-C", build, "-t", "commands", binary)
    cpus = [g[0] for g in topology()[:8]]
    if len(cpus) != 8:
        raise ValueError("need eight cores")
    info = [platform.release(), next(x for x in Path("/proc/cpuinfo").read_text().splitlines()
                                     if x.startswith("model name")),
            f"CPUs={cpus} power={power}", output("mpirun", "--version").splitlines()[0],
            output(commands.split()[0], "--version").splitlines()[0],
            "Open MPI --bind-to none, taskset per rank, explicit OMP_PLACES for teams",
            "OMP_DYNAMIC=false OMP_PROC_BIND=close GOMP_SPINCOUNT=300000",
            "One warmup per variant, 5 measured trials, reverse order in second batch",
            f"load before={os.getloadavg()}"]
    info += [x.replace(str(Path.cwd()), ".") for x in commands.splitlines() if " -c " in x]
    dest.mkdir(parents=True, exist_ok=False)
    with (dest / "ranks.csv").open("x", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(HEADER)
        for batch, n, steps, p, t in schedule():
            print(batch, n, steps, p, t, flush=True)
            data = launch(cpus, p, t, [build / binary, str(n), str(steps), str(t), batch])
            rows = list(csv.reader(data.splitlines()))
            if len(rows) != 1 + 45*p or rows[0] != FIELDS:
                raise ValueError("incomplete diagnostic output")
            for row in rows[1:]:
                writer.writerow([batch, n, steps, p, t, *row])
            f.flush()
    info.append(f"load after={os.getloadavg()}")
    (dest / "environment.txt").write_text("\n".join(info)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--power", default="unrecorded")
    args = parser.parse_args()
    collect(args.build, args.directory, args.power)
