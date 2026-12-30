"""Re-run all predicted direction changes in reverse case order, with fresh processes."""
import argparse
from pathlib import Path
from statistics import median

from cost_report import CASES, METHODS, OLD, NEW, expected, ORDER
from direction_report import read, table
from tune_report import compare
from cost_run import run

RECHECK = tuple(c for c in reversed(CASES) if expected(*c[:4], OLD)[0] != expected(*c[:4], NEW)[0])


def subset(rows, case):
    return [r for r in rows if (int(r["nx"]), r["layout"], int(r["rx"]), int(r["ry"])) == case[:4]]


def verify(raw, reference, data, cases=RECHECK, methods=METHODS, predict=expected):
    from tune_verify import collect
    for n, name, rx, ry, *_ in cases:
        folder = f"{n}-{name}-{rx}-{ry}"
        for filename in ("fields.csv", "history.csv", "cpu.txt"):
            if (raw/folder/filename).read_bytes() != (reference/folder/filename).read_bytes():
                raise ValueError(f"{folder} {filename} differs between runs")
    samples, _ = collect(raw, cases, methods, predict)
    (data/"repeat.csv").write_text(table(samples))


def validate(samples, history, repeat, cases=RECHECK, methods=METHODS, predict=expected):
    times = {"setup_ns", "total_ns", "selection_ns", "decision_ns"}
    def invariant(r):
        return {k: v for k, v in r.items() if k not in times}
    primary = [r for case in cases for r in subset(samples, case)]
    if list(map(invariant, repeat)) != list(map(invariant, primary)):
        raise ValueError("changed schedule, CPU, predictions or numerical audit")
    steps = [r for case in cases for r in subset(history, case)]
    return list(compare(repeat, steps, cases, methods, ORDER, predict))


def replay(data):
    summary = validate(*(read(data/(key+".csv")) for key in ("samples", "history", "repeat")))
    for case in RECHECK:
        old, new = subset(summary, case)[-2:]
        print(*case[:4], "adaptive / sweep-cost ms", old["total_ms"], new["total_ms"],
              "wins", new["wins"], "of", new["rounds"], "paired delta ms", new["paired_delta_ms"])
    for method in (OLD, NEW):
        rows = [r for r in summary if r["method"] == method]
        print(method, "sum medians (ms)", sum(r["total_ms"] for r in rows),
              "median selection (us)", median(r["selection_us"] for r in rows))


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
        run(args.exe.resolve(), args.raw, args.cpu, RECHECK)
        verify(args.raw, args.reference, args.data)
    replay(args.data)
