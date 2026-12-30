"""Collect the hybrid field, CLI and finite-volume audits outside the timer."""
import argparse
import csv
import os
from pathlib import Path
import re

from nonuniform_parallel import CASES, run

TEAMS = ((1, 4), (2, 2), (4, 1), (4, 2))


def check(build, output):
    os.environ["OMP_WAIT_POLICY"] = "PASSIVE"
    serial = [build/"heat2d_nonuniform"]
    mesh = ["13", "10", "0.67", "-0.38"]
    bc = ["D:40", "R:2:0", "N:4", "R:2:10"]
    limit = ["limit", *mesh, *bc]
    dt = run(serial+limit, 1).stdout.strip()
    args = [limit, ["verify"], *[["uniform", *mesh, str(n), dt, "20", *bc]
                                 for n in (0, 1, 2, 17, 64)]]
    refs = [(a, run(serial+a, 1).stdout) for a in args]
    comparisons, balance, scale = [], [], []
    for p, t in TEAMS:
        prefix = ["mpiexec", "--bind-to", "none", "-n", str(p)]
        result = run([*prefix, build/"nonuniform_hybrid_tests"], t)
        match = re.search(r"workers=(\d+) pairs=(\d+) max_current=(\S+) max_previous=(\S+)",
                          result.stderr)
        if not match or tuple(map(int, match.groups()[:2])) != (p, 1810):
            raise ValueError(f"incorrect comparison count: {result.stderr}")
        comparisons.append([p, t, *match.groups()[1:]])
        rows = list(csv.reader(result.stdout.splitlines()))
        if [row[:2] for row in rows[1:]] != [[case, "200"] for case in CASES]:
            raise ValueError("incomplete boundary test")
        if not balance:
            balance.append(["ranks", "threads", *rows[0]])
        balance.extend([p, t, *r] for r in rows[1:])
        cli = [*prefix, build/"heat2d_nonuniform_hybrid"]
        for a, expected in refs:
            if not expected or run(cli+a, t).stdout != expected:
                raise RuntimeError(f"CLI mismatch on {p}x{t} {a}")
        run(cli+["uniform", *mesh, "1", "1", "20", *bc], t, "nonuniform limit")
        if p == 4:
            run(cli+["uniform", "3", "2", "0", "0", "1", "0.001", "20", *bc], t,
                "more MPI ranks than physical rows")
        if p*t == 4:
            result = run([*prefix, build/"nonuniform_hybrid_scale", "64", "256", "1024"], t)
            rows = list(csv.reader(result.stdout.splitlines()))
            if [r[0] for r in rows[1:]] != ["64", "256", "1024"]:
                raise ValueError("incomplete scale test")
            if not scale:
                scale.append(["ranks", "threads", *rows[0]])
            scale.extend([p, t, *r] for r in rows[1:])
        print(f"{p}x{t} passed 1810 comparisons, 1000 audited steps, {len(refs)} CLI matches and rejection checks",
              flush=True)
    output.mkdir(parents=True, exist_ok=True)
    comparisons.insert(0, ["ranks", "threads", "pairs", "max_current", "max_previous"])
    for name, table in (("consistency", comparisons), ("balance", balance), ("heat", scale)):
        with (output/f"{name}.csv").open("w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(table)
    (output/"convergence.csv").write_text(refs[1][1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    check(args.build.resolve(), args.output)
