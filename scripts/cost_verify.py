"""Independent two-layer and geometry checks for each paired refinement."""
import argparse
from pathlib import Path

from tune_verify import collect
from cost_report import CASES, METHODS, expected, replay, summarize, table


def verify(raw, out, cases=CASES, methods=METHODS, predict=expected, report=summarize, audit=replay):
    samples, history = collect(raw, cases, methods, predict)
    summary = list(report(samples, history))
    out.mkdir(exist_ok=True, parents=True)
    for key, rows in (("samples", samples), ("history", history), ("summary", summary)):
        (out/(key+".csv")).write_text(table(rows))
    audit(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    verify(args.raw, args.out)
