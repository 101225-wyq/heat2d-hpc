"""Blocked comparison of three exchanges on the same four ranks and eight CPUs."""
import argparse
import csv
from itertools import permutations, product
from math import isfinite
from pathlib import Path

from mixed_hybrid_run import idle_window, launch, prepare

MODES = ("blocking", "split", "overlap")
CASES = tuple(product((256, 1024), ("DDDD", "DRNR", "RNDR")))
ORDERS = tuple(permutations(MODES))
BLOCKS = 36
JOBS = "block profile_first attempt mean_busy peak_busy job_s".split()
RECORDS = ("block slot position ranks threads N steps layout mode profile_first advance_s "
           "total_s profile_s max_current max_previous profile_current profile_previous").split()
WORKERS = ("block ranks N layout mode rank thread cpu first rows exchange_s compute_s "
           "halo_wait_s step_wait_s post_s wait_s").split()


def plan():
    # Within each six-job batch every case sees all permutations. Over six
    # batches each case sees each permutation in every case slot.
    for i in range(BLOCKS):
        batch, index = divmod(i, 6)
        cases = []
        for slot, delta in enumerate((0, 1, 5, 2, 4, 3), 1):
            k = (index + batch + delta) % 6
            n, layout = CASES[k]
            for pos, mode in enumerate(ORDERS[(index+k) % 6], 1):
                cases.append((slot, pos, n, layout, mode))
        yield i+1, (index+batch) % 2, cases


def collect(binary, directory, cpus, schedule, blocks, columns, encode, *, placements=None):
    """Keep the placement, timing and numeric checks common to both campaigns."""
    with ((directory/"records.csv").open("w", newline="") as raw,
          (directory/"workers.csv").open("w", newline="") as data,
          (directory/"jobs.csv").open("w", newline="") as log):
        records, workers, jobs = [csv.writer(f, lineterminator="\n") for f in (raw, data, log)]
        records.writerow(RECORDS)
        workers.writerow(columns)
        jobs.writerow(JOBS)
        for block, first, cases in schedule:
            if placements is not None:
                cpus = placements[block]
            gate = idle_window(cpus)
            args = [(n, encode(label, mode)) for _, _, n, label, mode in cases]
            lines, elapsed = launch(binary, cpus, 4, first, args)
            if len(lines) != len(cases)*9:
                raise ValueError("incomplete mixed overlap job")
            for i, (slot, pos, n, label, mode) in enumerate(cases):
                case = lines[9*i]
                if (case[:7] != ["case", "4", "2", str(n), "96", args[i][1], str(first)]
                        or len(case) != 14 or not all(isfinite(float(x)) for x in case[7:])
                        or not all(0 <= float(x) <= 1e-12 for x in case[10:])):
                    raise ValueError(f"bad field or record {case}")
                records.writerow([block, slot, pos, 4, 2, n, 96, label, mode, first, *case[7:]])
                for j, row in enumerate(lines[9*i+1:9*i+9]):
                    if (row[:4] != ["worker", str(j//2), str(j%2), str(cpus[j])]
                            or len(row) != len(columns)-4):
                        raise ValueError(f"bad thread {row}")
                    workers.writerow([block, 4, n, label, mode, *row[1:]])
            jobs.writerow([block, first, *gate, elapsed])
            for file in (raw, data, log):
                file.flush()
            print(f"block {block}/{blocks}, {elapsed:.2f} s", flush=True)


def run(build, directory, cpus):
    binary = prepare(build, directory, cpus)
    collect(binary, directory, cpus, plan(), BLOCKS, WORKERS, lambda label, mode: f"{label}:{mode}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cpus", type=int, nargs=8, default=list(range(0, 16, 2)))
    options = parser.parse_args()
    run(options.build, options.output, options.cpus)
