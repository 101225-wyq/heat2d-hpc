"""Fixed 4x2 DRNR. Measure instrumentation separately from the clean binary."""
import argparse
import csv
from contextlib import ExitStack
import gzip
from math import isfinite
from pathlib import Path

from mixed_hybrid_run import idle_window, launch, prepare
from mixed_pin_run import CPUS
from mixed_wave_run import WIDE

LEVELS = ("off", "wall", "cpu", "all", "sparse")
JOBS = "job offset attempt mean_busy peak_busy job_s".split()
KEY = "job slot mode level".split()
TRIAL = KEY+"setup_s advance_s finish_s current previous".split()
WORK = KEY+"rank thread cpu segments switches".split()
BLOCK = WORK[:6]+("step begin end outer start stop last cpu_ns cycles instructions "
                 "enabled_ns running_ns").split()
SWITCH = WORK[:6]+"out_ns in_ns preempt".split()
FILES = {"jobs.csv": JOBS, "records.csv": TRIAL, "workers.csv": WORK,
         "slices.csv.gz": BLOCK, "switches.csv": SWITCH}


def design(phase):
    if phase == "control":
        for j in range(4):
            modes = WIDE if j % 2 == 0 else WIDE[::-1]
            yield j+1, 0, [(m, "control") for m in modes]
        return
    if phase not in ("profile", "replica"):
        raise ValueError(phase)
    # Williams square of order 10. Within each ten launches each case
    # visits every slot and follows every other case once.
    choices = [(m, level) for level in LEVELS for m in WIDE]
    order = [0, 1, 9, 2, 8, 3, 7, 4, 6, 5]
    for j in range(40):
        base = j if phase == "profile" else 3*j+7
        offset = j % 8 if phase == "profile" else (7-j) % 8
        yield j+1, offset, [choices[(base+k) % 10] for k in order]


def encode(lines, files, job, cases):
    it = iter(lines)
    for slot, (mode, level) in enumerate(cases, 1):
        key = [job, slot, mode, level]
        r = next(it, [])
        if (len(r)!=7 or r[:2]!=["case", f"{mode}:{level}"]
                or any(not isfinite(float(v)) or float(v)<0 for v in r[2:])
                or float(r[3])<=0 or max(map(float, r[-2:]))>1e-12):
            raise ValueError(f"bad case {r}")
        files["records.csv"].writerow(key+r[2:])
        for i in range(8):
            w = next(it, [])
            if len(w)!=6 or w[:4]!=["worker", str(i//2), str(i%2), str(CPUS[i])]:
                raise ValueError(f"unexpected worker {w}")
            files["workers.csv"].writerow(key+w[1:])
            for name, kind, count in (("slices.csv.gz", "slice", w[4]),
                                      ("switches.csv", "switch", w[5])):
                for _ in range(int(count)):
                    line = next(it, [])
                    if line[:1]!=[kind] or len(line)+5!=len(FILES[name]):
                        raise ValueError(f"missing {kind}")
                    files[name].writerow(key+w[1:3]+line[1:])
    if next(it, None) is not None:
        raise ValueError("trailing data")


def run(build, directory, phase):
    binary = prepare(build, directory, list(CPUS)).with_name("mixed_cpu_bench")
    env = directory/"environment.txt"
    env.write_text(env.read_text().replace("96 timed steps, 96 independent diagnostic steps",
                                           "96 timed steps per diagnostic level")
                   + f"binary {binary.name} phase {phase} DRNR n=256 direct K=16\n"
                   + "CLOCK_MONOTONIC, CLOCK_THREAD_CPUTIME_ID, PERF_RECORD_SWITCH, "
                     "grouped user cycles and instructions; no MPI inside row segments\n")
    with ExitStack() as stack:
        files = {}
        for name, header in FILES.items():
            f = (gzip.open(directory/name, "wt", compresslevel=3, newline="")
                 if name.endswith("gz") else (directory/name).open("w", newline=""))
            files[name] = csv.writer(stack.enter_context(f), lineterminator="\n")
            files[name].writerow(header)
        for job, offset, cases in design(phase):
            gate = idle_window(CPUS)
            lines, elapsed = launch(binary, CPUS, 4, offset,
                                    [(256, f"{m}:{level}") for m, level in cases])
            encode(lines, files, job, cases)
            files["jobs.csv"].writerow([job, offset, *gate, elapsed])
            print(f"{phase} job {job} {elapsed:.2f}s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("phase", choices=("control", "profile", "replica"))
    args = parser.parse_args()
    run(args.build, args.directory, args.phase)
