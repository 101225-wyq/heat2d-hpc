"""Optional, separate measurement of Linux thread-local events for SIMD runs."""
import argparse
import csv
import os
from pathlib import Path
from statistics import median
from simd_run import metadata, output, steps

SIZES = (128, 1024, 3072)
VARIANTS = ("scalar", "baseline", "auto256", "avx2", "auto256_blocked8")
EVENTS = ("cycles", "instructions", "cache_references", "cache_misses")


def plan():
    for n in SIZES:
        for trial in range(1, len(VARIANTS) + 1):
            for pos in range(len(VARIANTS)):
                yield n, steps(n), VARIANTS[(pos+trial) % len(VARIANTS)], trial, pos+1


def collect(build, folder, cpu):
    if "CMAKE_BUILD_TYPE:STRING=Release" not in (build / "CMakeCache.txt").read_text().splitlines():
        raise ValueError("expected Release")
    os.sched_setaffinity(0, {cpu})
    output("cmake", "--build", build, "--target", "simd_probe")
    info = metadata(build, cpu, ["simd_probe"])
    folder.mkdir(parents=True, exist_ok=False)
    (folder / "environment.txt").write_text(info)
    with (folder / "events.csv").open("x", newline="") as f:
        writer = None
        for n, count, v, trial, pos in plan():
            if pos == 1:
                print(n, "repeat", trial, flush=True)
            data = output(build / "simd_probe", str(n), str(count), v)
            row, = csv.DictReader(data.splitlines())
            row.update(repeat=trial, position=pos)
            if writer is None:
                writer = csv.DictWriter(f, row.keys(), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()


def summarize(folder):
    expected = set(plan())
    samples = {}
    with (folder / "events.csv").open() as f:
        for r in csv.DictReader(f):
            n, count, v = int(r["n"]), int(r["steps"]), r["variant"]
            key = n, count, v, int(r["repeat"]), int(r["position"])
            values = tuple(int(r[e]) for e in EVENTS)
            if (key not in expected or int(r["enabled_ns"]) <= 0 or r["running_ns"] != r["enabled_ns"]
                    or min(values) < 0 or min(values[:2]) == 0 or not 0 <= float(r["max_abs_diff"]) <= 1e-12):
                raise ValueError(f"bad hardware count {r}")
            expected.remove(key)
            samples.setdefault((n, v), []).append([x/(n*n*count) for x in values])
    if expected:
        raise ValueError(f"missing record {next(iter(expected))}")
    with (folder / "summary.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["n", "variant"] + [e + "_per_update" for e in EVENTS])
        for n in SIZES:
            for v in VARIANTS:
                writer.writerow([n, v, *map(median, zip(*samples[n, v]))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--build", type=Path, help="collect into a new directory first")
    parser.add_argument("--cpu", type=int, default=0)
    args = parser.parse_args()
    if args.build:
        collect(args.build, args.directory, args.cpu)
    summarize(args.directory)
