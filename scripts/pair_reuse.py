"""Independent single-thread probe. Invoke under taskset on one Linux CPU."""
import csv
import os
from pathlib import Path
from statistics import median
import subprocess
import sys

DEPTHS = (1, 2, 4, 8)
UPDATES = 2048*256*16
PMU = "round position depth enabled_ns running_ns cycles instructions cache_refs cache_misses current_diff previous_diff".split()
EVENTS = "Ir I1mr ILmr Dr D1mr DLmr Dw D1mw DLmw".split()
SIM = ["depth", *EVENTS, "current_diff", "previous_diff"]


def run(*cmd):
    return subprocess.check_output(cmd, text=True).strip()


def save(path, fields, rows):
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def order(i):
    base = (1, 2, 8, 4)
    return tuple(DEPTHS[(DEPTHS.index(d)+i) % 4] for d in (base if i < 4 else base[::-1]))


def collect(root):
    if len(os.sched_getaffinity(0)) != 1:
        raise ValueError("pin one CPU using taskset")
    root.mkdir(parents=True, exist_ok=False)
    build = Path("build-hybrid/reuse")
    build.mkdir(parents=True, exist_ok=True)
    exe = str(build/"probe")
    cmd = ("g++ -std=c++17 -O3 -DNDEBUG -ffp-contract=off -Wall -Wextra -Wpedantic -Werror "
           "-fopenmp -Iinclude tools/pair_reuse.cpp src/field.cpp src/grid.cpp src/blocked.cpp "
           "src/solver.cpp -o " + exe)
    run(*cmd.split())
    with (root/"environment.txt").open("x") as out:
        print(cmd, run("uname","-r"), run("g++","--version").splitlines()[0],
              run("valgrind","--version"), os.sched_getaffinity(0), sep="\n", file=out)
        for event in ("cache-references","cache-misses"):
            print(event, (Path("/sys/bus/event_source/devices/cpu/events")/event).read_text().strip(),file=out)
    pmu = []
    for i in range(8):
        for pos,d in enumerate(order(i),1):
            pmu.append([i+1,pos,d,*run(exe,str(d),"pmu").split(",")])
    save(root/"pmu.csv",PMU,pmu)
    sim = []
    for d in DEPTHS:
        path = build/f"d{d}.txt"
        diff = run("valgrind","--tool=cachegrind","--cache-sim=yes","--instr-at-start=no",
                   "--D1=32768,8,64","--LL=1048576,8,64","--I1=32768,8,64",
                   f"--cachegrind-out-file={path}",f"--log-file={build}/d{d}.log",exe,str(d),"sim")
        lines = path.read_text().splitlines()
        if lines[4].split()[1:] != EVENTS or not lines[-1].startswith("summary:"):
            raise ValueError("unexpected Cachegrind format")
        sim.append([d,*lines[-1].split()[1:],*diff.split(",")])
    save(root/"cachegrind.csv",SIM,sim)


def read(path, header):
    with path.open() as file:
        data = csv.reader(file)
        if next(data) != header:
            raise ValueError("header mismatch")
        for row in data:
            values = list(map(int,row))
            if len(values)!=len(header) or min(values[:-2])<=0 or values[-2:] != [0,0]:
                raise ValueError("invalid counters or field mismatch")
            yield values


def report(root):
    records = read(root/"pmu.csv",PMU)
    counters = {d: [] for d in DEPTHS}
    for i in range(8):
        for pos,d in enumerate(order(i),1):
            row = next(records)
            if row[:3] != [i+1,pos,d] or row[3]!=row[4]:
                raise ValueError("bad order or multiplexed counters")
            counters[d].append(row[5:9])
    if next(records,None):
        raise ValueError("extra PMU record")
    print("depth cycles/LUP instructions/LUP refs/kLUP misses/kLUP D1sim/kLUP LLsim/kLUP")
    for d,row in zip(DEPTHS,read(root/"cachegrind.csv",SIM),strict=True):
        if row[0] != d:
            raise ValueError("unexpected depth")
        cycles,ins,refs,miss = map(median,zip(*counters[d]))
        vals = [cycles,ins,refs*1000,miss*1000,(row[5]+row[8])*1000,(row[6]+row[9])*1000]
        print(d,*(f"{x/UPDATES:.3f}" for x in vals))


if __name__ == "__main__":
    mode, directory = sys.argv[1:]
    if mode == "collect":
        collect(Path(directory))
    elif mode != "report":
        raise ValueError("expected collect or report")
    report(Path(directory))
