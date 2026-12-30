"""Predeclared time-step and initial-field controls, then serial timings."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
import subprocess

GRIDS = {30: ("run-8-19-3", 17, 9), 32: ("four-chain", 26, 16)}
METHODS = ("line-xyx", "line-yxy", "sweep-geometry", "sweep-transient")
KNOTS = tuple(range(28, 65, 4))
MODES = ("smooth", "x", "y", "mix", "tilt-x", "tilt-y")
UNSEEN = (34, 42, 50, 58)
CONTROLS = tuple((n, s, m) for n in GRIDS for s in sorted(KNOTS+UNSEEN) for m in MODES)
# Same set for both grids. No (time, mode) calibration point is timed.
TEST = ((32, "mix"), (40, "mix"), (48, "mix"), (64, "mix"),
        (40, "tilt-x"), (48, "tilt-y"), (34, "mix"), (42, "tilt-x"),
        (50, "x"), (58, "y"))
CASES = tuple((n, s, m) for s, m in TEST for n in GRIDS)
BATCH = {"controls": (CONTROLS, 0), "forward": (CASES, 8),
         "reverse": (CASES[::-1], 8), "prior": (CASES[:2], 24)}


def folder(root, case):
    n, s, m = case
    return root/f"{n}-{s}-{m}"


def run(exe, out, batch, cpu, jobs):
    def solve(case):
        n, steps, mode = case
        name, rx, ry = GRIDS[n]
        path = folder(out/batch, case)
        path.mkdir()
        args = [exe, "transient", mode, name, *map(str, (n, n, rx, ry, steps, .003, 1e-13, rounds)), path]
        if rounds:
            args = ["taskset", "-c", str(cpu), *args]
            print(datetime.now().isoformat(timespec="seconds"), batch, cpu, *case, flush=True)
        with (path/"records.csv").open("xb") as stream:
            subprocess.run(args, stdin=subprocess.DEVNULL, stdout=stream, timeout=180, check=True)
        if rounds:
            origin = folder(out/"controls", case)
            for file in ("fields.csv", "history.csv"):
                if (origin/file).read_bytes() != (path/file).read_bytes():
                    raise ValueError(f"changed {file} in {case}")

    cases, rounds = BATCH[batch]
    (out/batch).mkdir(parents=True)
    (out/batch/"cpu").write_text(str(cpu if rounds else -1)+"\n")
    with ThreadPoolExecutor(max_workers=1 if rounds else jobs) as pool:
        list(pool.map(solve, cases))
    print(batch, len(cases), "cases,", len(cases)*rounds*len(METHODS), "timings", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--batch", choices=BATCH, required=True)
    parser.add_argument("--cpu", type=int, default=8)
    parser.add_argument("--jobs", type=int, default=1, help="parallel control runs only")
    a = parser.parse_args()
    run(a.exe.resolve(), a.out, a.batch, a.cpu, a.jobs)
