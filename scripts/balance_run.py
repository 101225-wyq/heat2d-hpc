"""Collect matched OpenMP row assignments and a separate per-thread diagnostic pass."""
import argparse
import csv
import os
import platform
from pathlib import Path

from hybrid import launch, topology
from simd_run import output

MODES = "baseline local linear split overlap alternating weighted combined".split()
# The last job matches the 256 rows per rank in the four-rank focus case.
JOBS = [(1024, 1024, 192, 4, 2), (256, 256, 1536, 4, 2),
        (2048, 2048, 48, 4, 2), (3072, 3072, 24, 4, 2),
        (1024, 1024, 192, 2, 4), (1024, 256, 192, 1, 2)]
KEY = "batch nx ny steps ranks threads".split()
FIELDS = ("repeat position mode rank thread rows seconds max_s mpi ready work finish "
          "enabled_ns running_ns cycles instructions references misses diff").split()


def schedule(confirm=False):
    for batch in ("A", "B"):
        if confirm:
            yield (batch, 1024, 1024, 768, 4, 2)
            continue
        for job in (JOBS if batch == "A" else reversed(JOBS)):
            yield (batch, *job)


def collect(build, directory, power, counters, confirm=False):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build / "CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    cpus = [group[0] for group in topology()[:8]]
    if len(cpus) != 8:
        raise ValueError("need eight cores")
    target = "hybrid_balance"
    output("cmake", "--build", build, "--target", target)
    commands = output("ninja", "-C", build, "-t", "commands", target)
    cpu = next(x for x in Path("/proc/cpuinfo").read_text().splitlines()
               if x.startswith("model name"))
    measurement = ("confirmation only; 1 warmup per mode, 8 timed rounds, no counters"
                   if confirm else
                   f"counters={counters}; 1 warmup per mode, 8 timed + 5 diagnostic rounds")
    info = [platform.release(), cpu, f"CPU order={cpus} power={power}",
            output("mpirun", "--version").splitlines()[0],
            output(commands.split()[0], "--version").splitlines()[0],
            "Open MPI --bind-to none; taskset per rank; explicit OMP_PLACES",
            "OMP_DYNAMIC=false OMP_PROC_BIND=close GOMP_SPINCOUNT=300000",
            measurement,
            f"load before={os.getloadavg()}"]
    cache = Path(f"/sys/devices/system/cpu/cpu{cpus[0]}/cache")
    for entry in sorted(cache.glob("index*")):
        info.append(" ".join((entry / k).read_text().strip() for k in
                             ("level", "type", "size", "coherency_line_size", "shared_cpu_list")))
    info.extend(s.replace(str(Path.cwd()), ".") for s in commands.splitlines() if " -c " in s)
    directory.mkdir(parents=True, exist_ok=confirm)
    passes = [("time", "timings.csv"), ("counters" if counters else "profile", "threads.csv")]
    if confirm:
        passes = [("time", "confirm.csv")]
    for kind, file in passes:
        with (directory / file).open("x", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(KEY + FIELDS)
            for key in schedule(confirm):
                batch, nx, ny, steps, p, t = key
                print(kind, *key, flush=True)
                data = launch(cpus, p, t, [build / target, *map(str, (nx, ny, steps, t)), batch, kind])
                rows = list(csv.reader(data.splitlines()))
                if len(rows) != 1 + (64*p if kind == "time" else 40*p*t) or rows[0] != FIELDS:
                    raise ValueError("incomplete measurements")
                writer.writerows([*key, *row] for row in rows[1:])
                f.flush()
        info.append(f"load after {kind}={os.getloadavg()}")
        filename = "confirm.txt" if confirm else "environment.txt"
        (directory / filename).write_text("\n".join(info)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--power", default="unrecorded")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--confirm", action="store_true", help="time four times as many steps for 1024², 4x2")
    group.add_argument("--counters", action="store_true", help="require Linux perf_event_open")
    args = parser.parse_args()
    collect(args.build, args.directory, args.power, args.counters, args.confirm)
