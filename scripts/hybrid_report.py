"""Replay hybrid trials from rank-level CSV. No benchmark execution or plotting."""
import argparse
import csv
from math import isfinite
from pathlib import Path
from statistics import mean, median
import sys

from hybrid_diagnose import HEADER, MODES, NAMES, schedule

COLUMNS = ("batch n steps ranks threads mode median_ms min_ms max_ms base_ratio "
           "split_ratio wins_vs_base profile_ms mpi_us ready_us compute_us finish_us "
           "halo_us barrier_us useful_GBs stream_GBs max_abs_diff").split()


def read_trial(reader, key, repeat, pos, mode):
    _, _, steps, ranks, threads = key
    count = {"halo": 512, "barrier": 2048}.get(mode, steps)
    values = []
    for rank in range(ranks):
        fields = next(reader, [])
        expected = (*key, repeat, pos, mode, count, rank)
        if len(fields) != len(HEADER) or fields[:10] != list(map(str, expected)):
            raise ValueError(f"wrong or missing record {expected}")
        row = list(map(float, fields[10:]))
        elapsed, maximum, mpi, ready, calc, finish, diff = row
        if not all(isfinite(x) and x >= 0 for x in row) or elapsed <= 0 or diff > 1e-12:
            raise ValueError(f"invalid measurement {expected}")
        if mode.startswith("p_"):
            # One MPI caller. All three other channels are means across the team.
            if (mpi <= 0 or calc <= 0 or finish <= 0 or
                    (mode == "p_overlap") != (ready == 0) or
                    mpi/threads + ready + calc + finish > elapsed + 1e-6):
                raise ValueError(f"inconsistent profile {expected}")
        elif any((mpi, ready, calc, finish)):
            raise ValueError(f"unexpected phase data {expected}")
        values.append(row)
    slowest = max(v[0] for v in values)
    if any(v[1] != slowest or v[-1] != values[0][-1] for v in values):
        raise ValueError(f"invalid reduction {expected}")
    # Per-rank wall times use MAX. Phase means answer a different question.
    return (slowest, *(mean(v[i] for v in values) for i in range(2, 6)), values[0][-1])


def summarize(path):
    records = []
    with path.open(newline="") as f:
        reader = csv.reader(f)
        if next(reader, None) != HEADER:
            raise ValueError("unexpected data header")
        for key in schedule():
            batch, n, steps, _, _ = key
            trials = {name: [] for name in NAMES}
            for rep in range(1, 6):
                for pos in range(9):
                    slot = (pos+rep) % 3
                    idx = pos//3*3 + (slot if batch == "forward" else 2-slot)
                    mode = NAMES[idx]
                    trials[mode].append(read_trial(reader, key, rep, pos+1, mode))

            def times(name):
                return [v[0] for v in trials[name]]

            base, split = times("baseline"), times("split")
            useful = 16*n*n*steps/1e9
            for mode in MODES:
                normal, prof = times(mode), trials["p_"+mode]
                mid = median(normal)
                phases = [median(v[i] for v in prof)*1e6/steps for i in range(1, 5)]
                records.append((*key, mode, mid*1000, min(normal)*1000, max(normal)*1000,
                                median(base)/mid, median(split)/mid,
                                sum(t < b for t, b in zip(normal, base)),
                                median(v[0] for v in prof)*1000, *phases,
                                median(times("halo"))*1e6/512, median(times("barrier"))*1e6/2048,
                                useful/mid, useful/median(times("stream")),
                                max(v[-1] for v in trials[mode]+prof)))
        if next(reader, None) is not None:
            raise ValueError("unexpected extra data")
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    rows = summarize(args.directory / "ranks.csv")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(COLUMNS)
    for row in rows:
        out.writerow([f"{x:.10g}" if isinstance(x, float) else x for x in row])
