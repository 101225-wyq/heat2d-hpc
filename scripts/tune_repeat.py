"""Second batch for every case that switched sweep orientation, in reverse order."""
import argparse
import os
from pathlib import Path
from statistics import median
import subprocess

from tune_report import METHODS, NEW, OLD, read, table

RECHECK = ((28, "triple", 32, 16), (32, "x-extra", 16, 16), (28, "x-extra", 64, 64))
ROUNDS = 14


def case(r):
    return int(r["nx"]), r["layout"], int(r["rx"]), int(r["ry"])


def run(exe, out, cpu):
    os.sched_setaffinity(0, {cpu})
    for n, name, rx, ry in RECHECK:
        folder = out/f"{n}-{name}-{rx}-{ry}"
        folder.mkdir(parents=True, exist_ok=False)
        print(n, name, rx, ry, flush=True)
        args = [exe, "tune", name, *map(str, (n, n, rx, ry, 32, .003, 1e-13, ROUNDS)), folder]
        result = subprocess.run(args, stdout=subprocess.PIPE, stdin=subprocess.DEVNULL,
                                timeout=900, check=True)
        (folder/"samples.csv").write_bytes(result.stdout)
        (folder/"cpu.txt").write_text(str(cpu)+"\n")


def check(raw, reference, out):
    from selector_verify import check_fields
    from tune_report import expected
    records = []
    for n, name, rx, ry in RECHECK:
        folder = f"{n}-{name}-{rx}-{ry}"
        # Same build and input must reproduce both fields and the true residual history.
        for f in ("fields.csv", "history.csv", "cpu.txt"):
            if (raw/folder/f).read_bytes() != (reference/folder/f).read_bytes():
                raise ValueError(f"{folder} {f} differs between batches")
        choice = {p: expected(n, name, rx, ry, p)[0] for p in (OLD, NEW)}
        pred, errors = check_fields(raw/folder, n, name, rx, ry, METHODS, choice)
        cpu = int((raw/folder/"cpu.txt").read_text())
        for r in read(raw/folder/"samples.csv"):
            records.append(dict(**r, cpu=cpu, predicted=pred, spectral_delta=errors[r["method"]]))
    out.write_text(table(records))


def replay(data):
    samples = read(data/"samples.csv")
    repeat = read(data/"repeat.csv")
    if len(repeat) != len(RECHECK)*ROUNDS*len(METHODS):
        raise ValueError("incomplete sweep comparison")
    changed_times = {"selection_ns", "decision_ns", "setup_ns", "total_ns"}
    def state(r):
        return {k: v for k, v in r.items() if k not in changed_times}
    for key in RECHECK:
        old = [r for r in samples if case(r) == key and int(r["round"]) <= ROUNDS]
        rows = [r for r in repeat if case(r) == key]
        if len(rows) != ROUNDS*len(METHODS) or list(map(state, rows)) != list(map(state, old)):
            raise ValueError("changed numerical results, decisions, CPU or schedule")
        for r in rows:
            d, p, s, t = (int(r[k]) for k in ("decision_ns", "selection_ns", "setup_ns", "total_ns"))
            if not (0 < s < t and (0 < d <= p < s if r["method"] in (OLD, NEW) else d == p == 0)):
                raise ValueError("invalid nested timings")
        a, b = ([int(r["total_ns"])/1e6 for r in rows if r["method"] == m] for m in (OLD, NEW))
        print(*key, "V1 / adaptive median ms", median(a), median(b), "wins",
              sum(y < x for x, y in zip(a, b)), "of", ROUNDS, "paired delta ms",
              median(y-x for x, y in zip(a, b)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path)
    parser.add_argument("--cpu", type=int)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--data", type=Path, required=True)
    args = parser.parse_args()
    if args.exe:
        if args.cpu is None or not args.reference or not args.raw:
            parser.error("rerun needs --cpu, --reference and --raw")
        run(args.exe.resolve(), args.raw, args.cpu)
        check(args.raw, args.reference, args.data/"repeat.csv")
    replay(args.data)
