"""Additional forty-round check for the two historical failures, kept separate."""
import argparse
from pathlib import Path
from statistics import median

from cost_repeat import subset
from direction_report import read, table
from geometry_report import CASES, METHODS, OLD, NEW, ORDER, expected
from geometry_run import run
from tune_report import compare

FOCUS = tuple((*case[:5], 40) for case in CASES if case[4] == "prior")


def verify(raw, reference, data):
    from tune_verify import collect
    for n, name, rx, ry, *_ in FOCUS:
        folder = f"{n}-{name}-{rx}-{ry}"
        for filename in ("fields.csv", "history.csv", "cpu.txt"):
            if (raw/folder/filename).read_bytes() != (reference/folder/filename).read_bytes():
                raise ValueError("different fields, history or affinity")
    rows, _ = collect(raw, FOCUS, METHODS, expected)
    (data/"focus.csv").write_text(table(rows))


def check(main, history, focus):
    def audit(r):
        return {k: v for k, v in r.items() if k not in
                ("round", "total_ns", "setup_ns", "selection_ns", "decision_ns")}
    for case in FOCUS:
        if list(map(audit, subset(focus, case))) != 2*list(map(audit, subset(main, case))):
            raise ValueError("changed decisions, schedule, processor or numerical audit")
    steps = [r for case in FOCUS for r in subset(history, case)]
    return list(compare(focus, steps, FOCUS, METHODS, ORDER, expected))


def replay(data):
    samples, history, focus, repeat = (read(data/(k+".csv")) for k in ("samples", "history", "focus", "repeat"))
    results = check(samples, history, focus)
    for case in FOCUS:
        print("case", *case[:4])
        for r in subset(results, case)[1:]:
            print(r["method"], "iterations / selection us / median ms / p90 ms / paired wins",
                  r["iterations"], r["selection_us"], r["total_ms"], r["p90_ms"], r["wins"])
        for old, new in ((OLD, NEW), ("line-yxy", "line-xyx")):
            a, b = ([int(r["total_ns"])/1e6 for batch in (samples, repeat, focus)
                     for r in subset(batch, case) if r["method"] == m] for m in (old, new))
            diff = sorted(j-i for i, j in zip(a, b))
            if len(diff) != 80:
                raise ValueError("expected 80 paired rounds")
            print("pooled", old, new, "ms", median(a), median(b), "saved %", 100*(1-median(b)/median(a)),
                  "wins", sum(v < 0 for v in diff), "paired median ms", median(diff),
                  "order 31,50", diff[30], diff[49])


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
            p.error("focus needs --reference, --raw and --cpu")
        run(args.exe.resolve(), args.raw, args.cpu, FOCUS)
        verify(args.raw, args.reference, args.data)
    replay(args.data)
