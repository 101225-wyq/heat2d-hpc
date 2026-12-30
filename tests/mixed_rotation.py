"""Optional eight-slot check of the physical rotation used by the benchmark."""
import argparse
import csv
from io import StringIO
from math import isfinite
import os
from pathlib import Path
import subprocess

N = 33  # 34 rows, including both walls
DRNR = ("D:20", "R:2:0", "N:4", "R:2:10")
RNDR = (DRNR[3], DRNR[2], DRNR[0], DRNR[1])


def solve(build, ranks, walls, exchange=None, poll_rows=None):
    args = ["uniform", str(N), "96", str(1/(8*N*N)), "25", *walls]
    if ranks:
        command = ["mpirun", "--bind-to", "none", "-n", str(ranks),
                   build/"heat2d_mixed_hybrid"]
        if exchange is not None:
            command.extend(["--exchange", exchange])
        if poll_rows is not None:
            command.extend(["--poll-rows", str(poll_rows)])
    else:
        command = [build/"heat2d_mixed"]
    output = subprocess.check_output(
        [*command, *args], text=True, timeout=60, stdin=subprocess.DEVNULL,
        env=dict(os.environ, OMP_NUM_THREADS=str(8//ranks if ranks else 1),
                 OMP_DYNAMIC="FALSE"))
    rows = list(csv.DictReader(StringIO(output)))
    field = {(int(r["i"]), int(r["j"])): float(r["u"]) for r in rows}
    if (len(rows) != (N+1)**2 or len(field) != len(rows)
            or any(not isfinite(u) or not (0 <= i <= N and 0 <= j <= N)
                   for (i, j), u in field.items())):
        raise ValueError("invalid field")
    return field


def check(build, exchange=None, poll_rows=None):
    serial = solve(build, 0, DRNR)
    print("ranks,threads,N,steps,original_error,rotated_error,rotation_error")
    for p in (1, 2, 4, 8):
        a = solve(build, p, DRNR, exchange, poll_rows)
        b = solve(build, p, RNDR, exchange, poll_rows)
        # Counterclockwise rotation maps (x,y) to (1-y,x).
        errors = (max(abs(a[q]-v) for q, v in serial.items()),
                  max(abs(b[N-j, i]-v) for (i, j), v in serial.items()),
                  max(abs(b[N-j, i]-v) for (i, j), v in a.items()))
        if max(errors) > 1e-12:
            raise ValueError(f"rotation failed for {p} ranks: {errors}")
        print(p, 8//p, N, 96, *errors, sep=",")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    fixed = tuple(f"direct-i{i}-o{o}" for i in (0,4,8) for o in (0,4,8))+("direct-i8-o8-4","direct-i8-o8-pair","direct-i8-o8-4-pair")
    fixed += tuple(f"direct-i8-o8-pair-{suffix}" for suffix in ("in","out","down"))
    parser.add_argument("--exchange", choices=fixed+("blocking", "split", "overlap", "poll", "limited", "recv", "some", "staged", "direct", "direct-compact", "direct-pair", "direct-wide", "direct-cut", "direct-face", "direct-tuned", "direct-balance", "shift"))
    parser.add_argument("--poll-rows", type=int)
    args = parser.parse_args()
    if args.exchange in fixed+("poll", "limited", "recv", "some", "staged", "direct", "direct-compact", "direct-pair", "direct-wide", "direct-cut", "direct-face", "direct-tuned", "direct-balance", "shift"):
        if args.poll_rows is None or not 1 <= args.poll_rows <= 2147483647:
            parser.error("polling requires --poll-rows in 1..2147483647")
    elif args.poll_rows is not None:
        parser.error("--poll-rows requires a polling mode")
    check(args.build.resolve(), args.exchange, args.poll_rows)
