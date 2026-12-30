"""Trace direct on a fixed 4 x 2 team, in balanced ABBA / BAAB independent jobs."""
import argparse
import csv
import gzip
import subprocess
from math import isfinite
from pathlib import Path

from mixed_hybrid_run import idle_window, launch, prepare
from mixed_pin_run import CPUS
from mixed_tail_run import WORKERS as BASE

JOBS = "job profile_first attempt mean_busy peak_busy job_s".split()
TRIALS = ("job slot mode profile_first advance_s total_s profile_s "
          "max_current max_previous profile_current profile_previous").split()
INDEX = ["job", "slot", "mode"]
WORKERS = INDEX + BASE[5:]
EVENTS = INDEX + ("rank step begin_ns posted_ns ready_ns received_ns edges_ns sent_ns "
                  "arrive_ns leave_ns test_ns peer_begin_ns peer_arrive_ns peer_leave_ns").split()
MODES = ("direct", "direct-compact")
BARRIER = ("direct", "direct-pair")
WIDE = ("direct", "direct-wide")


def setup(build, output, barrier):
    binary = prepare(build, output, list(CPUS))
    if barrier:
        with (output/"environment.txt").open("a") as log:
            print("Only the two-thread end-of-step synchronization changes.", file=log)
            if Path("/usr/bin/dpkg-query").is_file():
                version = subprocess.run(["dpkg-query", "-W", "libgomp1"], text=True,
                                         capture_output=True, check=False)
                if version.returncode == 0:
                    print(version.stdout.strip(), file=log)
    return binary


def design(repeat=False, control=False, barrier=False):
    choices = BARRIER if barrier else MODES
    if control:
        for j in range(1, 5):
            yield j, 1, (choices if j % 2 else choices[::-1]) if barrier else ("direct",)
        return
    for i in range(48):
        # Each four-job block crosses both orders with both diagnostic orders.
        batch, k = divmod(i, 4)
        row = (k + batch) % 4 if not repeat else (3*k+batch+1) % 4
        a, b = choices if row % 2 == 0 else choices[::-1]
        yield i+1, row//2, (a, b, b, a)


def run(build, output, repeat=False, control=False, barrier=False):
    binary = setup(build, output, barrier)
    if control:
        binary = binary.with_name("mixed_barrier_control" if barrier else "mixed_wave_control")
    with (output/"environment.txt").open("a") as log:
        print("binary", binary.name, "repeat", int(repeat), "control", int(control), file=log)
        print("Single shared node and time namespace; CLOCK_MONOTONIC relative ns; "
              "4x2 DRNR N=256 K=16. Step IDs start at 1.", file=log)
    with ((output/"jobs.csv").open("w", newline="") as lf,
          (output/"records.csv").open("w", newline="") as rf,
          (output/"workers.csv").open("w", newline="") as wf,
          gzip.open(output/"steps.csv.gz", "wt", newline="", compresslevel=3) as ef):
        jobs, trials, workers, events = [csv.writer(f, lineterminator="\n") for f in (lf, rf, wf, ef)]
        for file, header in zip((jobs, trials, workers, events), (JOBS, TRIALS, WORKERS, EVENTS)):
            file.writerow(header)
        for job, first, modes in design(repeat, control, barrier):
            args = [(256, f"DRNR:{m}:16:timeline") for m in modes]
            gate = idle_window(CPUS)
            lines, elapsed = launch(binary, CPUS, 4, first, args)
            if len(lines) != 393*len(modes):
                raise ValueError("incomplete trace")
            for i, mode in enumerate(modes):
                key = (job, i+1, mode)
                start = 393*i
                trial = lines[start]
                if (len(trial) != 14 or trial[:7] != ["case", "4", "2", "256", "96", args[i][1], str(first)]
                        or not all(isfinite(float(x)) for x in trial[7:])
                        or not all(0 <= float(x) <= 1e-12 for x in trial[10:])):
                    raise ValueError(f"bad trial {trial}")
                trials.writerow([*key, *trial[6:]])
                for j, w in enumerate(lines[start+1:start+9]):
                    if (w[:4] != ["worker", str(j//2), str(j%2), str(CPUS[j])]
                            or len(w) != len(WORKERS)-2):
                        raise ValueError("wrong worker")
                    workers.writerow([*key, *w[1:]])
                for j, e in enumerate(lines[start+9:start+393]):
                    if e[:3] != ["step", str(j%4), str(1+j//4)] or len(e) != len(EVENTS)-2:
                        raise ValueError("wrong event")
                    events.writerow([*key, *e[1:]])
            jobs.writerow([job, first, *gate, elapsed])
            for f in (lf, rf, wf, ef):
                f.flush()
            print(f"job {job} {modes[0]} {elapsed:.2f}s", flush=True)


PLAIN = INDEX + "advance_s total_s max_current max_previous".split()


def plain_plan(barrier=False, wide=False):
    choices = WIDE if wide else BARRIER if barrier else MODES
    for j in range(64):
        a, b = choices if j % 4 in (0, 3) else choices[::-1]
        yield j+1, (a, b, b, a, b, a, a, b)


def untraced(build, output, barrier=False, wide=False):
    binary = setup(build, output, barrier)
    env = output/"environment.txt"
    if wide:
        with env.open("a") as log:
            print("Only independent row interiors change. Original direct OpenMP barrier.", file=log)
    env.write_text(env.read_text().replace(", 96 independent diagnostic steps", ", no diagnostic")
                   + "4x2 DRNR N=256 K=16 plain only, 8 trials per job\n")
    with ((output/"jobs.csv").open("w", newline="") as jf,
          (output/"records.csv").open("w", newline="") as rf):
        jobs, raw = [csv.writer(f, lineterminator="\n") for f in (jf, rf)]
        jobs.writerow(JOBS)
        raw.writerow(PLAIN)
        for job, modes in plain_plan(barrier, wide):
            gate = idle_window(CPUS)
            args = [(256, f"DRNR:{m}:16:plain") for m in modes]
            lines, elapsed = launch(binary, CPUS, 4, 0, args)
            for i, (m, row) in enumerate(zip(modes, lines, strict=True)):
                if (len(row)!=6 or row[:2]!=["plain", args[i][1]]
                        or not all(isfinite(float(x)) for x in row[2:])
                        or not all(0 <= float(x) <= 1e-12 for x in row[4:])):
                    raise ValueError("bad untraced run")
                raw.writerow([job, i+1, m, *row[2:]])
            jobs.writerow([job, 0, *gate, elapsed])
            jf.flush()
            rf.flush()
            print(f"plain job {job} {elapsed:.2f}s", flush=True)


def options(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--wide", action="store_true", help="plain only: direct and direct-wide")
    modes.add_argument("--barrier", action="store_true",
                        help="compare direct versus direct-pair and use worker delay controls")
    phase = parser.add_mutually_exclusive_group()
    phase.add_argument("--repeat", action="store_true")
    phase.add_argument("--control", action="store_true")
    phase.add_argument("--plain", action="store_true")
    args = parser.parse_args()
    if args.wide and not args.plain:
        parser.error("--wide requires --plain")
    return args


if __name__ == "__main__":
    args = options(__doc__)
    if args.plain:
        untraced(args.build, args.output, args.barrier, args.wide)
    else:
        run(args.build, args.output, args.repeat, args.control, args.barrier)
