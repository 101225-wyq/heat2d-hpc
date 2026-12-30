"""Time four or eight implicit solvers and independently reconstruct the last two full fields."""
import argparse
import csv
import io
import os
from pathlib import Path
import subprocess
import time

import numpy as np

from accuracy_modes import discrete
from direction_report import METHODS, DUAL_METHODS


def cases():
    yield 24, 1, 1
    for r in (4, 16, 64):
        yield 24, r, 1
        yield 24, 1, r
        yield 24, r, r
    for x, y in ((64, 4), (4, 64), (64, 16), (16, 64)):
        yield 24, x, y
    for x, y in ((1, 1), (1, 64), (64, 1), (64, 64)):
        yield 48, x, y


def check_fields(folder, n, rx, ry, steps, methods=METHODS):
    solution, exact = discrete(n, n, rx, ry)
    expected = np.stack([solution(steps, True, lag)+1+.25*(steps-lag)/(64*steps)
                         for lag in (0, 1)])
    with (folder/"fields.csv").open(newline="") as f:
        fields = list(csv.DictReader(f))
    if len(fields) != len(methods)*(n+1)**2:
        raise ValueError("incomplete field export")
    result = {}
    for method in methods:
        values = np.array([[float(r[k]) for r in fields if r["method"] == method]
                           for k in ("current", "previous")]).reshape(expected.shape)
        delta = float(np.max(np.abs(expected-values)))
        if not delta < 1e-9:
            raise ValueError(f"{method} discrete field mismatch: {delta}")
        result[method] = delta
    return result, float(np.max(np.abs(solution(steps, True)-exact)))


def run(exe, out, cpu, rounds, dual=False):
    methods = DUAL_METHODS if dual else METHODS
    command = [exe, "dual"] if dual else [exe]
    if rounds < 12 or rounds % len(methods):
        raise ValueError("need complete balanced blocks and at least 12 samples per method")
    os.sched_setaffinity(0, {cpu})
    steps = 32
    for n, rx, ry in cases():
        root = out/f"{n}-{rx}-{ry}"
        root.mkdir(exist_ok=False, parents=True)
        print(time.strftime("%H:%M:%S"), n, rx, ry, flush=True)
        result = subprocess.run([*command, *map(str, (n, n, rx, ry, steps, .003, 1e-13, rounds)), root],
                                stdout=subprocess.PIPE, stdin=subprocess.DEVNULL, text=True,
                                timeout=900, check=True)
        rows = list(csv.DictReader(io.StringIO(result.stdout)))
        if len(rows) != len(methods)*rounds:
            raise ValueError("incomplete timing matrix")
        delta, predicted = check_fields(root, n, rx, ry, steps, methods)
        for row in rows:
            if not abs(float(row["error"])-predicted) < 1e-9:
                raise ValueError("inconsistent error against continuous solution")
            row.update(cpu=cpu, spectral_delta=delta[row["method"]], predicted=predicted)
        with (root/"samples.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cpu", type=int, required=True)
    parser.add_argument("--dual", action="store_true")
    parser.add_argument("--rounds", type=int)
    args = parser.parse_args()
    if args.rounds is None:
        args.rounds = 16 if args.dual else 12
    run(args.exe.resolve(), args.out, args.cpu, args.rounds, args.dual)
