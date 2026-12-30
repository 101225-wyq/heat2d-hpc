"""Collect end-to-end adaptive solves on the same pinned CPUs as the fixed controls."""
import argparse
import csv
import os
from pathlib import Path
import platform

from hybrid import launch, topology
from simd_run import output

MODES = ("baseline", "overlap", "combined", "adaptive")
JOBS = [(256, 256, 512, 4, 2), (1024, 1024, 192, 4, 2), (1024, 1024, 768, 4, 2),
        (2048, 2048, 48, 4, 2), (2048, 2048, 96, 4, 2), (1024, 1024, 192, 2, 4),
        (769, 515, 257, 3, 2), (1024, 256, 192, 1, 2)]
KEY = "batch nx ny steps ranks threads".split()
TRIAL = KEY + ["repeat", "position"]
TIME = TRIAL + "mode seconds current_diff previous_diff".split()
TRACE = TRIAL + ("epoch rank length prefix choice shift mpi primary worker base_s "
                 "equal_s shift_s reverse_s").split()


def schedule():
    for batch, jobs in (("A", JOBS), ("B", reversed(JOBS))):
        for job in jobs:
            yield (batch, *job)


def prepare(build, directory, power, protocol):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build/"CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    cpus = [group[0] for group in topology()[:8]]
    if len(cpus) != 8:
        raise ValueError("need eight distinct cores")
    target = "hybrid_adaptive"
    output("cmake", "--build", build, "--target", target)
    commands = output("ninja", "-C", build, "-t", "commands", target)
    cpu = next(x for x in Path("/proc/cpuinfo").read_text().splitlines()
               if x.startswith("model name"))
    info = [platform.release(), cpu, f"CPU order={cpus} power={power}",
            output("mpirun", "--version").splitlines()[0],
            output(commands.split()[0], "--version").splitlines()[0],
            "Open MPI --bind-to none, taskset per rank, explicit OMP_PLACES",
            "OMP_DYNAMIC=false OMP_PROC_BIND=close GOMP_SPINCOUNT=300000",
            protocol,
            f"load before={os.getloadavg()}"]
    info.extend(line.replace(str(Path.cwd()), ".") for line in commands.splitlines()
                if " -c " in line)
    directory.mkdir(exist_ok=False, parents=True)
    return cpus, build/target, info


def collect(build, directory, power):
    cpus, target, info = prepare(build, directory, power,
                                 "Per mode: 1 warmup, 8 timed complete solves including all adaptation")
    with (directory/"timings.csv").open("x", newline="") as wall, \
         (directory/"decisions.csv").open("x", newline="") as trace:
        times, choices = (csv.writer(f, lineterminator="\n") for f in (wall, trace))
        times.writerow(TIME)
        choices.writerow(TRACE)
        for key in schedule():
            batch, nx, ny, steps, p, t = key
            print(*key, flush=True)
            cmd = [target, *map(str, (nx, ny, steps, t)), batch]
            data = launch(cpus, p, t, cmd)
            for row in csv.reader(data.splitlines()):
                if row[0] == "time" and len(row) == 7:
                    times.writerow((*key, *row[1:]))
                elif row[0] == "decision" and len(row) == 16:
                    choices.writerow((*key, *row[1:]))
                else:
                    raise ValueError(f"invalid record {row}")
            wall.flush()
            trace.flush()
    info.append(f"load after={os.getloadavg()}")
    (directory/"environment.txt").write_text("\n".join(info)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--power", default="unrecorded")
    args = parser.parse_args()
    collect(args.build, args.output, args.power)
