"""Audit raw trials, then summarize one-core Heat2D results without fitting a roof."""
import argparse
import csv
import math
from pathlib import Path
from statistics import median

from roof_calibrate import experiments
from simd_run import NAMES, REPEATS, SIZES, steps

CONFIRM = ("avx2_blocked8", "auto256_blocked8", "blocked8", "avx2", "auto256", "baseline")
LONG = {3072: 24, 2048: 48, 1024: 192}
FLOP = 9
BYTES = 16


def records(folder, fields):
    with (folder / "timings.csv").open(newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != fields.split():
            raise ValueError(f"unexpected schema in {folder}")
        for r in reader:
            if None in r or None in r.values():
                raise ValueError(f"malformed row in {folder}")
            t = float(r["seconds"])
            diff = float(r["max_abs_diff"])
            if not math.isfinite(t) or t <= 0 or not 0 <= diff <= 1e-12:
                raise ValueError(f"invalid measurement {r}")
            yield r, t


def calibration(folder):
    expected = {(mode, n, passes, i) for mode, n, passes in experiments()
                for i in range(1, REPEATS + 1)}
    rates = {}
    for r, t in records(folder, "mode count passes repeat seconds work rate max_abs_diff"):
        mode, n, passes = r["mode"], int(r["count"]), int(r["passes"])
        key = mode, n, passes, int(r["repeat"])
        work = (2 if mode == "compute" else BYTES) * n * passes
        rate = work / t / 1e9
        if (key not in expected or int(r["work"]) != work or float(r["max_abs_diff"]) != 0
                or not math.isfinite(rate) or not math.isclose(float(r["rate"]), rate, rel_tol=1e-12)):
            raise ValueError(f"bad calibration {r}")
        expected.remove(key)
        rates.setdefault((mode, n), []).append(rate)
    if expected:
        raise ValueError(f"missing calibration {next(iter(expected))}")
    return median(rates["compute", 40]), {n: median(rates["stream", (n+2)**2]) for n in SIZES}


def summarize(folder, compute, bandwidth, confirm=False):
    schedule = LONG if confirm else {n: steps(n) for n in SIZES}
    names, repeats = (CONFIRM, 6) if confirm else (NAMES, REPEATS)
    expected = {(n, count, trial, pos, names[(trial + pos - 1) % len(names)])
                for n, count in schedule.items() for trial in range(1, repeats + 1)
                for pos in range(1, len(names) + 1)}
    samples = {}
    for r, t in records(folder, "n steps variant repeat position seconds max_abs_diff"):
        n, v = int(r["n"]), r["variant"]
        key = n, int(r["steps"]), int(r["repeat"]), int(r["position"]), v
        if key not in expected:
            raise ValueError(f"unexpected or duplicate trial {key}")
        expected.remove(key)
        samples.setdefault((n, v), []).append((t, float(r["max_abs_diff"])))
    if expected:
        raise ValueError(f"missing trial {next(iter(expected))}")
    rows = []
    for n, count in schedule.items():
        base = median(t for t, _ in samples[n, "baseline"])
        stream = bandwidth[n]
        for v in names:
            times, errors = zip(*samples[n, v])
            sec = median(times)
            rate = FLOP * n*n * count / sec / 1e9
            if not math.isfinite(rate):
                raise ValueError("non-finite throughput")
            # Time tiling changes reuse. Don't assign the one-step traffic model.
            model = None if "blocked" in v else min(compute, stream * FLOP / BYTES)
            rows.append(dict(n=n, steps=count, variant=v, repeats=repeats,
                             working_mib=BYTES*(n+2)**2 / 2**20, median_s=sec,
                             min_s=min(times), max_s=max(times), max_abs_diff=max(errors),
                             gflops=rate, speedup=base/sec, stream_gbs=stream,
                             compute_gflops=compute, ridge=compute/stream, model_gflops=model,
                             fraction_of_model=rate/model if model else None))
    return rows


def report(folder):
    folders = [folder, folder / "confirm", folder / "cal"]
    machines = []
    for path in folders:
        lines = (path / "environment.txt").read_text().splitlines()
        markers = tuple(x for x in lines if x.startswith(("cpu=", "model name", "c++ (")))
        if len(markers) != 3 or "threads=1 ranks=1" not in markers[1]:
            raise ValueError(f"incomplete machine information in {path}")
        machines.append(markers)
    if len(set(machines)) != 1:
        raise ValueError("incompatible CPU, affinity or compiler")
    compute, streams = calibration(folders[2])
    results = [summarize(folder, compute, streams),
               summarize(folders[1], compute, streams, True)]
    for path, rows in zip(folders, results):
        with (path / "summary.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(path, sum(r["repeats"] for r in rows), "trials, max_abs_diff",
              max(r["max_abs_diff"] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    try:
        report(parser.parse_args().directory)
    except (OSError, ValueError) as err:
        parser.error(str(err))
