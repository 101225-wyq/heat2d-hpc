"""Paired fixed/legacy/expanded/adaptive trials, with a separate collective-timing pass."""
from contextlib import nullcontext
import argparse
import csv
import os
from pathlib import Path

from adaptive_run import prepare, JOBS as PREVIOUS, KEY
from hybrid import launch

# Six previously measured active configurations, three new rectangles and a fallback.
JOBS = [x for x in PREVIOUS if x[2] >= 64 and x[3] > 1] + [
    (897, 639, 641, 4, 2), (1153, 389, 1051, 2, 4), (385, 263, 1091, 4, 2),
    (640, 640, 48, 4, 2)]
MODES = ("combined", "legacy", "expanded", "adaptive")
TRIAL = ["phase", *KEY, "repeat", "position", "mode"]
TIME = TRIAL + "seconds current_diff previous_diff".split()
TRACE = TRIAL + ("epoch rank length prefix choice shift mpi primary worker base_s equal_s "
                 "shift_s reverse_s combined_s a1 b1 b2 a2 reductions reduction_s").split()


def ordered_jobs(configurations):
    for phase in ("time", "diagnose"):
        for batch, jobs in (("A", configurations), ("B", reversed(configurations))):
            for job in jobs:
                yield (phase, batch, *job)


def schedule():
    return ordered_jobs(JOBS)


def collect(build, directory, power, jobs=schedule, prefix="",
            protocol="Per mode and pass: 1 warmup, then 8 timed or 4 diagnostic solves", launcher=launch, metrics=None):
    cpus, target, info = prepare(build, directory, power, protocol)
    resources = (directory/"metrics.csv").open("x", newline="") if metrics else nullcontext()
    with resources as stream, (directory/"timings.csv").open("x", newline="") as wall, \
         (directory/"decisions.csv").open("x", newline="") as trace:
        times, decisions = (csv.writer(f, lineterminator="\n") for f in (wall, trace))
        if metrics:
            counters = csv.writer(stream, lineterminator="\n")
            counters.writerow(metrics)
        times.writerow(TIME)
        decisions.writerow(TRACE)
        for key in jobs():
            phase, batch, nx, ny, steps, ranks, team = key
            print(*key, flush=True)
            cmd = [target, *map(str, (nx, ny, steps, team)), batch, prefix+phase]
            for row in csv.reader(launcher(cpus, ranks, team, cmd).splitlines()):
                if row[0] == "time" and len(row) == 7:
                    times.writerow((*key, *row[1:]))
                elif metrics and row[0] == "metrics" and len(row)-1+len(key) == len(metrics):
                    counters.writerow((*key, *row[1:]))
                elif row[0] == "decision" and len(row) == 24:
                    decisions.writerow((*key, *row[1:]))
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
