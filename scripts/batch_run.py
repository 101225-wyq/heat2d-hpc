"""Time a fixed six-input queue with 6, 3 or 1 MPI launches per queue."""
import argparse
import csv
import itertools
import json
from pathlib import Path
import platform
from random import Random
import subprocess
from tempfile import TemporaryDirectory
import time

from hybrid import launch, topology
from stability_run import FOCUS, busy, placement, sample

BATCHES = (1, 2, 6)
CASES = 6
NX, NY, STEPS, RANKS, TEAM = FOCUS


def schedule():
    rng = Random(5354)
    orders = list(itertools.permutations(BATCHES))
    for epoch in range(4):
        for offset, order in enumerate(rng.sample(orders, len(orders)), 1):
            for slot, batch in enumerate(order, 1):
                yield epoch*len(orders)+offset, slot, batch


def quiet_start(cpus):
    for attempt in range(1, 61):
        before = sample()
        time.sleep(0.5)
        after = sample()
        load = busy(before, after, cpus)
        mean = sum(load)/len(load)
        if mean <= .05 and max(load) <= .25 and before[2] == after[2]:
            return attempt, mean, max(load), after
    raise RuntimeError("no quiet start in 30 s, keep partial evidence")


def clock():
    return time.clock_gettime_ns(time.CLOCK_MONOTONIC)


def measure(cpus, cmd, batch, mode=None):
    # No artificial sleep or reference generation between jobs. Close the
    # previous time window and open the next at the very same instant.
    outputs = []
    stamps = [clock()]
    for first in range(1, CASES+1, batch):
        args = [*cmd, str(first), str(batch)]
        if mode is not None:
            args.append(mode)
        outputs.append(launch(cpus, RANKS, TEAM, args))
        stamps.append(clock())
    rows = []
    for i, text in enumerate(outputs):
        rows.append(["launch", stamps[i], stamps[i+1]])
        rows.extend(csv.reader(text.splitlines()))
    return rows, (stamps[-1]-stamps[0])/1e6


def environment(build, binary, power):
    def read(*cmd):
        return subprocess.check_output(cmd, text=True).strip()

    return "\n".join((
        platform.release(), next(line for line in Path("/proc/cpuinfo").read_text().splitlines()
                                 if "model name" in line), "power="+power,
        read("mpicxx", "--version").splitlines()[0], read("mpirun", "--version").splitlines()[0],
        "OMP_DYNAMIC=false OMP_PROC_BIND=close GOMP_SPINCOUNT=300000 taskset front",
        "adaptive-block8 steps=8,24 cap=normal; CLOCK_MONOTONIC ns",
        "git blob "+read("git", "hash-object", binary),
        read("ninja", "-C", build, "-t", "commands", binary.name).replace(str(Path.cwd()), ".")
    ))+"\n"


def capture(build, directory, power, *, init_plan=None):
    binary = build/"hybrid_batch"
    flags = (build/"CMakeCache.txt").read_text().splitlines()
    if "CMAKE_BUILD_TYPE:STRING=Release" not in flags:
        raise ValueError("expected Release build")
    stamp = binary.stat()
    cpus = placement("front")
    directory.mkdir(parents=True, exist_ok=False)
    (directory/"topology.json").write_text(json.dumps(topology())+"\n")
    (directory/"environment.txt").write_text(environment(build, binary, power))
    with TemporaryDirectory(dir=build) as temp, (directory/"raw.csv").open("x", newline="") as f:
        cmd = [binary, str(NX), str(NY), Path(temp)/"refs"]
        subprocess.run([*cmd, "reference"], check=True)
        writer = csv.writer(f, lineterminator="\n")
        for block, slot, key in (schedule() if init_plan is None else init_plan):
            batch, mode = (key, None) if init_plan is None else (CASES, key)
            attempt, mean, peak, before = quiet_start(cpus)
            rows, elapsed = measure(cpus, cmd, batch, mode)
            after = sample()
            other = busy(before, after, before[0].keys()-set(cpus))
            writer.writerow(["group", block, slot, key, attempt, mean, peak,
                             sum(other)/len(other), after[2]-before[2]])
            writer.writerows(rows)
            f.flush()
            current = binary.stat()
            if (current.st_ino, current.st_mtime_ns) != (stamp.st_ino, stamp.st_mtime_ns):
                raise ValueError("binary changed during capture")
            checks = [r for r in rows if r[0]=="case"]
            if ([int(r[1]) for r in checks] != list(range(1, CASES+1)) or
                    any(not float(r[6])==float(r[7])==0 for r in checks)):
                raise ValueError("missing solve or numerical mismatch")
            if mode is not None and rows[1]!=["mode", mode]:
                raise ValueError("initialization mode mismatch")
            print(block, slot, key, round(elapsed, 2), "ms", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--power", required=True)
    args = parser.parse_args()
    capture(args.build, args.directory, args.power)
