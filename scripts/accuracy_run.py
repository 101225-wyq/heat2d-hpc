"""Choose step counts independently; warm up, audit and time all methods on one CPU."""
import argparse
import csv
import io
from math import ceil
import os
from pathlib import Path
import subprocess
import time

from accuracy_modes import predictor, select


def plan():
    for r in (1, 4, 8, 12, 16, 24, 32, 64):
        for suite in (("tight", "loose") if r in (4, 12, 24, 64) else ("loose", "tight")):
            yield suite, 24, 16, r
    for r in (32, 64, 128):
        yield "matched", 24, 16, r
    # Retest the fixed budgets on a second spatial resolution.
    for r in (1, 8, 16, 32):
        yield "tight", 48, 32, r
    # Additional samples to narrow the initial 32..64 transition.
    for r in (48, 56, 60):
        yield "matched", 24, 16, r


def design(suite, nx, ny, r):
    error = predictor(nx, ny, r)
    stable = ceil(((nx*r)**2+ny**2)/32)
    if suite == "matched":
        # The rounded production limit can require one extra step. Use
        # the smaller reference error and check the actual ratio in C++.
        budget = 1.05*min(error(stable, False), error(stable+1, False))
    else:
        budget = {"loose": .01, "tight": .003}[suite]
    steps = select(error, budget)
    return error, budget, steps, stable


def execute(exe, out, cpu, rounds, scenarios=None):
    os.sched_setaffinity(0, {cpu})
    if rounds < 12 or rounds % 4:
        raise ValueError("use at least 12 rounds, in complete blocks of four")
    out.mkdir(exist_ok=True, parents=True)
    for suite, nx, ny, ratio in (plan() if scenarios is None else scenarios):
        error, budget, steps, stable = design(suite, nx, ny, ratio)
        spec = f"{suite}-{nx}-{ny}-{ratio}"
        path = out/(spec+".csv")
        print(time.strftime("%H:%M:%S"), spec, steps, budget, flush=True)
        cmd = [str(exe), str(nx), str(ny), str(ratio), str(steps), str(budget), "1e-13", str(rounds)]
        if suite == "matched":
            cmd.append("matched")
        process = subprocess.run(cmd, check=True, text=True, stdout=subprocess.PIPE,
                                 stdin=subprocess.DEVNULL, timeout=600)
        rows = list(csv.DictReader(io.StringIO(process.stdout)))
        if len(rows) != rounds*4:
            raise ValueError("incomplete timing records")
        for row in rows:
            n, be = int(row["steps"]), row["method"] != "explicit"
            if (n != steps if be else n not in (stable, stable+1)):
                raise ValueError("unexpected step count")
            predicted = error(n, be)
            if not abs(float(row["error"])-predicted) < 1e-9:
                raise ValueError(f"{spec}: discrete error mismatch {row['error']} vs {predicted}")
            row.update(suite=suite, cpu=cpu, predicted=predicted,
                       previous=error(steps-1, True) if be and steps > 1 else "")
        with path.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--cpu", required=True, type=int)
    parser.add_argument("--rounds", default=12, type=int)
    a = parser.parse_args()
    execute(a.exe.resolve(), a.out, a.cpu, a.rounds)
