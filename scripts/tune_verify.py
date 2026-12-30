"""Independent two-layer and geometry checks for each paired refinement."""
import argparse
from pathlib import Path

from selector_verify import check_fields
from tune_report import CASES, METHODS, expected, read, replay, summarize, table


def collect(raw, cases, methods, predict):
    samples, history = [], []
    for n, name, rx, ry, _, _ in cases:
        folder = raw/f"{n}-{name}-{rx}-{ry}"
        cpu = int((folder/"cpu.txt").read_text())
        choices = {m: predict(n, name, rx, ry, m)[0] for m in methods[-2:]}
        predicted, errors = check_fields(folder, n, name, rx, ry, methods, choices)
        for r in read(folder/"samples.csv"):
            if (int(r["nx"]), r["layout"], int(r["rx"]), int(r["ry"])) != (n, name, rx, ry):
                raise ValueError("wrong data directory")
            samples.append(dict(**r, cpu=cpu, predicted=predicted, spectral_delta=errors[r["method"]]))
        history.extend(dict(nx=n, layout=name, rx=rx, ry=ry, **r) for r in read(folder/"history.csv"))
    return samples, history


def verify(raw, out):
    samples, history = collect(raw, CASES, METHODS, expected)
    summary = list(summarize(samples, history))
    out.mkdir(exist_ok=True, parents=True)
    for key, rows in (("samples", samples), ("history", history), ("summary", summary)):
        (out/(key+".csv")).write_text(table(rows))
    replay(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    verify(args.raw, args.out)
