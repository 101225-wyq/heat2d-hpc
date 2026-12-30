"""Run balanced pair or variable-tile batches. Write each raw case separately for offline checks."""
import argparse
from pathlib import Path
import os
import subprocess
import time

from direction_report import DUAL_METHODS

METHODS = DUAL_METHODS + ("block-auto",)
LAYOUTS = ("uniform", "first", "last", "cross", "inner-even", "inner-odd", "ends", "split", "adjacent")
CASES = tuple((24, name) for name in LAYOUTS) + ((48, "first"), (48, "last"))


VAR_METHODS = METHODS + ("block-var",)
VAR_LAYOUTS = ("uniform", "inner-odd", "adjacent", "shifted", "left-two", "right-two",
               "x-two", "y-two", "triple")
VAR_CASES = tuple((24, name) for name in VAR_LAYOUTS) + ((48, "adjacent"),)


def run(exe, out, cpu, variable=False):
    os.sched_setaffinity(0, {cpu})
    mode, cases, rounds = ("var", VAR_CASES, 20) if variable else ("pair", CASES, 18)
    for n, name in cases:
        folder = out/f"{n}-{name}"
        folder.mkdir(parents=True, exist_ok=False)
        ratio = 1 if name == "uniform" else 64
        args = [exe, mode, name, *map(str, (n, n, ratio, ratio, 32, .003, 1e-13, rounds)), folder]
        print(time.strftime("%H:%M:%S"), n, name, flush=True)
        result = subprocess.run(args, stdout=subprocess.PIPE, stdin=subprocess.DEVNULL,
                                timeout=900, check=True)
        (folder/"cpu.txt").write_text(str(cpu)+"\n")
        (folder/"samples.csv").write_bytes(result.stdout)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cpu", type=int, required=True)
    parser.add_argument("--var", action="store_true")
    args = parser.parse_args()
    run(args.exe.resolve(), args.out, args.cpu, args.var)
