"""Replay schedule choices independently and compare complete, paired solves."""
import argparse
import csv
from math import isfinite
from pathlib import Path
from statistics import median

from adaptive_run import KEY, MODES, TIME, TRACE, schedule
from balance_report import compare, save

SUMMARY = KEY + [m+"_ms" for m in MODES] + (
    "prefix_steps baseline_steps equal_steps shifted_steps reverse_steps "
    "probe_mpi_us median_proposal max_proposal max_diff").split()
EFFECTS = KEY + "control ratio_of_medians paired_ratio min_ratio max_ratio wins".split()


def sensitivity(directory):
    """A model diagnostic only. Keep measured compute costs and set MPI to zero."""
    with (directory/"decisions.csv").open(newline="") as f:
        samples = capped = changed = applied = epochs = switches = 0
        previous = None
        for row in csv.DictReader(f):
            if int(row["prefix"]) == 0:
                continue
            rank, team, p, ny = (int(row[k]) for k in ("rank", "threads", "ranks", "ny"))
            if rank == 0:
                epochs += 1
                if int(row["epoch"]) > 1:
                    switches += row["choice"] != previous
                previous = row["choice"]
            rows = ny//p + int(rank < ny%p)
            shift = int(row["shift"])
            samples += 1
            capped += shift == ((rows+team-1)//team)//4
            applied += shift > 0 and int(row["choice"]) in (2, 3)
            changed += shift != transfer(rows, team, 0, float(row["primary"]), float(row["worker"]))
    return (f"epochs={epochs} strategy_changes={switches} rank_probes={samples} "
            f"at_cap={capped} applied_nonzero={applied} changed_without_mpi={changed}")


def read(reader, expected, size):
    row = next(reader, [])
    if len(row) != size or row[:len(expected)] != list(map(str, expected)):
        raise ValueError(f"missing, misordered or invalid row for {expected}")
    numbers = list(map(float, row[len(expected):]))
    if not all(isfinite(v) and v >= 0 for v in numbers):
        raise ValueError(f"invalid numerical record for {expected}")
    return numbers


def transfer(rows, team, mpi, primary, worker):
    q = (rows + team - 1)//team
    w = (rows - q + team - 2)//(team - 1)
    excess = mpi + primary - worker
    if excess <= .05*(mpi + primary):
        return 0
    cost = primary/q + worker/w/(team-1)
    return int(min(q//4, excess/cost) + .5)


def audit_epoch(reader, trial, epoch, length, active):
    _, nx, ny, _, ranks, team, _, _ = trial
    times, shifts = [], []
    common = None
    for rank in range(ranks):
        values = read(reader, (*trial, epoch, rank, length), len(TRACE))
        prefix, choice, shift, mpi, primary, worker, *scores = values
        if not active:
            if any(values):
                raise ValueError("fallback must use only baseline")
            continue
        if min(mpi, primary, worker) <= 0:
            raise ValueError("missing overlap probe")
        rows = ny//ranks + int(rank < ny % ranks)
        if shift != transfer(rows, team, mpi, primary, worker):
            raise ValueError("inconsistent transfer estimate")
        if rank and common != (prefix, choice, scores):
            raise ValueError("collective schedule differs across ranks")
        common = prefix, choice, scores
        shifts.append(int(shift))
        times.append(mpi*1e6/4)
    if not active:
        return 0, 0, times, shifts
    largest = (ny + ranks - 1)//ranks
    footprint = 16*(nx+2)*((largest+team-1)//team)
    reverse = 2**20 < footprint <= 4*2**20
    mask = [True, True, any(shifts), reverse]
    if [s > 0 for s in scores] != mask:
        raise ValueError("unexpected set of candidates")
    width = 2*max(1, length//192) if reverse else min(5, max(1, length//96))
    if prefix != 6 + 3*sum(mask)*width or prefix >= length:
        raise ValueError("incorrect prefix length")
    best = min((s, i) for i, s in enumerate(scores) if s > 0)[1]
    if choice != (best if scores[best] < .97*scores[0] else 0):
        raise ValueError("incorrect winner or threshold")
    return int(prefix), int(choice), times, shifts


def summarize(directory):
    summaries, effects = [], []
    with (directory/"timings.csv").open(newline="") as f, (directory/"decisions.csv").open(newline="") as g:
        wall, trace = csv.reader(f), csv.reader(g)
        if next(wall, []) != TIME or next(trace, []) != TRACE:
            raise ValueError("wrong CSV header")
        for key in schedule():
            batch, _, ny, steps, ranks, team = key
            active = steps >= 64 and ranks > 1 and team > 1 and ny//ranks >= 4*team
            times = {m: [] for m in MODES}
            counts = [0]*5
            mpi, shifts, diff = [], [], 0
            for rep in range(1, 9):
                for pos in range(1, 5):
                    trial = (*key, rep, pos)
                    index = (0, 1, 3, 2)[pos-1 if batch == "A" else 4-pos]
                    mode = MODES[(index+rep+(batch == "B")) % 4]
                    seconds, current, previous = read(wall, (*trial, mode), len(TIME))
                    diff = max(diff, current, previous)
                    if seconds <= 0 or diff > 1e-12:
                        raise ValueError("invalid wall time or field mismatch")
                    times[mode].append(seconds)
                    if mode != "adaptive":
                        continue
                    left, epoch = steps, 0
                    while left:
                        epoch += 1
                        length = 512 if active and left >= 576 else left
                        prefix, choice, probes, estimates = audit_epoch(trace, trial, epoch, length, active)
                        counts[0] += prefix
                        counts[choice+1] += length-prefix
                        mpi.extend(probes)
                        shifts.extend(estimates)
                        left -= length
            if sum(counts) != 8*steps:
                raise ValueError("time step accounting mismatch")
            diagnostics = [median(mpi), median(shifts), max(shifts)] if active else [""]*3
            summaries.append((*key, *(median(times[m])*1000 for m in MODES), *counts, *diagnostics, diff))
            for control in MODES[:-1]:
                effects.append((*key, control, *compare(times[control], times["adaptive"])))
        if next(wall, None) is not None or next(trace, None) is not None:
            raise ValueError("unexpected extra rows")
    return summaries, effects


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    summary, effects = summarize(args.directory)
    args.output.mkdir(exist_ok=True, parents=True)
    save(args.output/"summary.csv", SUMMARY, summary)
    save(args.output/"effects.csv", EFFECTS, effects)
    print(f"Verified {len(summary)} groups and {len(effects)} paired comparisons")
    print(sensitivity(args.directory))
