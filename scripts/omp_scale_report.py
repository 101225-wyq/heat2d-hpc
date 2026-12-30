"""Validate the complete OpenMP run, then compute ratios of medians."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import median
from omp_scale_run import FIELDS, PARALLEL, SERIAL, plan


def load(folder, confirm):
    groups = json.loads((folder / "siblings.json").read_text())
    cpus = [c for g in groups for c in g]
    if len(set(cpus)) != len(cpus) or any(type(c) is not int or c < 0 for c in cpus):
        raise ValueError("bad topology")
    expected = {}
    for n, count, place, team in plan(groups, confirm):
        variants = SERIAL if place == "serial" else PARALLEL
        for trial in range(1, 6):
            for pos in range(len(variants)):
                key = n, place, len(team), trial, pos+1
                expected[key] = count, "|".join(map(str, team)), variants[(trial+pos) % len(variants)]
    samples = {}
    with (folder / "timings.csv").open(newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != ["placement", *FIELDS]:
            raise ValueError("bad schema")
        for r in reader:
            if None in r or None in r.values():
                raise ValueError("malformed row")
            n, place, p = int(r["n"]), r["placement"], int(r["threads"])
            key = n, place, p, int(r["repeat"]), int(r["position"])
            v = r["variant"]
            if expected.pop(key, None) != (int(r["steps"]), r["cpus"], v):
                raise ValueError(f"bad trial {key}")
            seconds, error = float(r["seconds"]), float(r["max_abs_diff"])
            if (not math.isfinite(seconds) or seconds <= 0 or
                    not 0 <= error <= (0 if v == "stream" else 1e-12)):
                raise ValueError(f"invalid measurement {key}")
            samples.setdefault((n, place, p, v), []).append((seconds, error))
    if expected:
        raise ValueError(f"missing trial {next(iter(expected))}")
    return groups, samples


def summary(folder, confirm=False):
    groups, samples = load(folder, confirm)
    times = {k: median(t for t, _ in x) for k, x in samples.items()}
    rows = []
    for n, steps, place, team in plan(groups, confirm):
        p = len(team)
        baseline = times[n, "serial", 1, "auto256_blocked8"]
        plain = times[n, "serial", 1, "auto256"]
        serial = place == "serial"
        if not serial:
            bw = 16 * (n+2)**2 * steps / times[n, place, p, "stream"] / 1e9
        for v in SERIAL if serial else PARALLEL:
            key = n, place, p, v
            sec = times[key]
            trial, errors = zip(*samples[key])
            stream = v == "stream"
            solve = not serial and not stream
            speed = None if stream else baseline / sec
            rows.append(dict(n=n, steps=steps, placement=place, threads=p, variant=v,
                             median_s=sec, min_s=min(trial), max_s=max(trial),
                             speedup=speed, efficiency=speed/p if solve else None,
                             glups=n*n*steps/sec/1e9 if not stream else None,
                             stream_gbs=bw if not serial else None, max_abs_diff=max(errors),
                             serial_s=baseline, serial_unblocked_s=plain,
                             vs_omp=times[n, place, p, "omp"]/sec if solve else None,
                             vs_own_one=times[n, "spread", 1, v]/sec if not (serial or confirm) else None))
    return rows


def report(folder, confirm):
    rows = summary(folder, confirm)
    for name, subset in (("summary", [r for r in rows if r["placement"] != "serial"
                                      and r["variant"] != "stream"]),
                         ("controls", [r for r in rows if r["placement"] == "serial"
                                       or r["variant"] == "stream"])):
        with (folder / (name + ".csv")).open("w", newline="") as f:
            writer = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(subset)
    print(len(rows)*5, "trials, max_abs_diff", max(r["max_abs_diff"] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    try:
        report(args.directory, args.confirm)
    except (OSError, ValueError) as e:
        parser.error(str(e))
