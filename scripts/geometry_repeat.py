"""Reverse every changed geometry and compare both batches by round."""
import argparse
from pathlib import Path

from cost_pairs import pairs
from cost_repeat import verify, validate
from direction_report import table
from geometry_report import CASES, RECHECK, METHODS, OLD, NEW, expected, summarize
from geometry_run import run


def compare_repeat(samples, history, repeat):
    return validate(samples, history, repeat, RECHECK, METHODS, expected)


def paired(data):
    return list(pairs(data, CASES, RECHECK, summarize, compare_repeat, OLD, NEW))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exe", type=Path)
    p.add_argument("--cpu", type=int)
    p.add_argument("--raw", type=Path)
    p.add_argument("--reference", type=Path)
    p.add_argument("--data", type=Path, required=True)
    args = p.parse_args()
    if args.exe:
        if not (args.reference and args.raw and args.cpu is not None):
            p.error("repeat needs --reference, --raw and --cpu")
        run(args.exe.resolve(), args.raw, args.cpu, RECHECK)
        verify(args.raw, args.reference, args.data, RECHECK, METHODS, expected)
    rows = paired(args.data)
    path = args.data/"pairs.csv"
    if args.exe:
        path.write_text(table(rows))
    if table(rows) != path.read_text():
        raise ValueError("round pairing differs from archive")
    for r in rows:
        if r["batch"] == "reverse":
            print(r["n"], r["layout"], r["rx"], r["ry"], r["old_ms"], r["new_ms"], r["wins"],
                  r["paired_ms"], r["low_ms"], r["high_ms"])
