"""Matched movement and length controls. Only iteration counts are used for calibration."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

from direction_report import read, table


def design():
    # Preserve both starts when extending three to four cuts.
    for n, rx, ry in ((28, 16, 8), (32, 24, 16), (28, 24, 16), (32, 16, 8),
                      (36, 16, 8), (36, 24, 16), (28, 32, 16), (32, 32, 16), (36, 32, 16)):
        q, m = n//4, n//2-1
        for i, j in ((0, 0), (n//8, n//8), (q, q), (q, n-q-3), (m, m), (q, m), (m, q),
                     (q-1, q), (q+1, q), (q, q-1), (q, q+1)):
            for k in (3, 4):
                yield n, f"run-{i}-{j}-{k}", rx, ry


def folder(case):
    n, name, rx, ry = case
    return f"{n}-{name}-{rx}-{ry}"


def run(exe, raw, jobs):
    def solve(case):
        n, name, rx, ry = case
        path = raw/folder(case)
        path.mkdir(parents=True, exist_ok=False)
        args = [exe, "cost", name, *map(str, (n, n, rx, ry, 32, .003, 1e-13, 0)), path]
        with (path/"samples.csv").open("xb") as out:
            subprocess.run(args, stdin=subprocess.DEVNULL, stdout=out, timeout=120, check=True)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(solve, design()))


def extract(raw):
    for case in design():
        n, name, rx, ry = case
        path = raw/folder(case)
        rows = read(path/"samples.csv")
        for m in ("line-xyx", "line-yxy"):
            r, = [x for x in rows if x["method"] == m]
            if (int(r["nx"]), r["layout"], int(r["rx"]), int(r["ry"])) != case:
                raise ValueError("unexpected probe case")
            yield {k: r[k] for k in ("layout", "nx", "ny", "rx", "ry", "steps", "rtol", "method",
                                      "iterations", "max_iter", "residual", "error", "node", "region",
                                      "global", "cumulative", "field_delta", "transpose_delta")}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path, required=True)
    p.add_argument("--exe", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    if args.exe:
        run(args.exe.resolve(), args.raw, args.jobs)
    args.out.write_text(table(list(extract(args.raw))))
