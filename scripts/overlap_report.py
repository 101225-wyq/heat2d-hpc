"""Validate every rank in both passes, then compare matched MPI halo schedules."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import median

from overlap_run import FIELDS, NAMES, schedule

TIMES = ("seconds", "max_s", "post_s", "wait_s", "compute_s", "max_abs_diff")


def audit(rows, runs):
    """Require one complete set of rank records for every planned solve."""
    specs = {(n, len(cpus)): (steps, cpus) for n, steps, cpus in runs}
    checked = {}
    for row in rows:
        if None in row or any(x is None for x in row.values()):
            raise ValueError("malformed CSV row")
        n, p, rank, trial, profile = (int(row[k]) for k in ("n", "p", "rank", "repeat", "profile"))
        name = row["variant"]
        key = (n, p, name, profile, trial)
        if ((n, p) not in specs or not 0 <= rank < p or profile not in (0, 1)
                or name not in NAMES or not 1 <= trial <= 5):
            raise ValueError(f"unexpected solve {key}, rank {rank}")
        steps, cpus = specs[n, p]
        position = (NAMES.index(name) - trial) % 4 + 1
        if (int(row["cpu"]) != cpus[rank] or int(row["rows"]) != n//p + (rank < n % p)
                or int(row["position"]) != position or int(row["steps"]) != steps):
            raise ValueError(f"unexpected placement, order or workload {key}")
        values = {k: float(row[k]) for k in TIMES}
        elapsed, slowest, post, wait, compute, err = (values[k] for k in TIMES)
        if (not all(math.isfinite(x) and x >= 0 for x in values.values())
                or not 0 < elapsed <= slowest or err > 1e-12
                or post + wait + compute > elapsed + 1e-10
                or (not profile and (post or wait or compute))
                or (profile and (not compute or not wait or bool(post) != (name != "blocking")))):
            raise ValueError(f"invalid error, timer or phase {key}, rank {rank}")
        group = checked.setdefault(key, {})
        if rank in group:
            raise ValueError(f"duplicate {key}, rank {rank}")
        group[rank] = dict(values, rank=rank, repeat=trial)

    if len(checked) != len(specs)*len(NAMES)*2*5:
        raise ValueError("missing solve")
    critical = {}
    for key, ranks in checked.items():
        if len(ranks) != key[1]:
            raise ValueError(f"incomplete solve {key}")
        sample = max(ranks.values(), key=lambda r: (r["seconds"], -r["rank"]))
        if any(r["max_s"] != sample["seconds"] or r["max_abs_diff"] != sample["max_abs_diff"]
               for r in ranks.values()):
            raise ValueError(f"inconsistent MPI_MAX or field error {key}")
        critical[key] = sample
    return critical


def summarize(folder, confirm=False, focus=False):
    groups = json.loads((folder / "siblings.json").read_text())
    cpus = [x for group in groups for x in group]
    if len(set(cpus)) != len(cpus) or any(type(x) is not int or x < 0 for x in cpus):
        raise ValueError("invalid CPU topology")
    runs = list(schedule(groups, confirm, focus))
    with (folder / "ranks.csv").open(newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != FIELDS:
            raise ValueError("unexpected CSV header")
        data = audit(reader, runs)
    results = []
    for n, steps, cpus in sorted(runs):
        p = len(cpus)
        raw = {v: [data[n, p, v, 0, i]["max_s"] for i in range(1, 6)] for v in NAMES}
        for v in NAMES:
            times = raw[v]
            t = median(times)
            diagnostic = [data[n, p, v, 1, i] for i in range(1, 6)]
            # Preserve rank, repetition and component times of one actual run.
            sample = sorted(diagnostic, key=lambda r: r["max_s"])[2]
            waits = [r["wait_s"] for r in diagnostic]
            results.append(dict(
                n=n, steps=steps, p=p, variant=v, median_s=t, min_s=min(times), max_s=max(times),
                speedup=median(raw["blocking"])/t, vs_immediate=median(raw["immediate"])/t,
                vs_split=median(raw["split"])/t,
                wins_vs_split=sum(x < y for x, y in zip(times, raw["split"])),
                profile_s=sample["max_s"], profile_rank=sample["rank"], profile_repeat=sample["repeat"],
                post_s=sample["post_s"], wait_s=sample["wait_s"], compute_s=sample["compute_s"],
                min_wait_s=min(waits), max_wait_s=max(waits),
                max_abs_diff=max(data[n, p, v, flag, i]["max_abs_diff"]
                                 for flag in (0, 1) for i in range(1, 6))))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    which = parser.add_mutually_exclusive_group()
    which.add_argument("--confirm", action="store_true", help="twice the steps at 8 and 16 ranks")
    which.add_argument("--focus", action="store_true", help="only the 2048 x 2048, 16-rank, 96-step case")
    args = parser.parse_args()
    results = summarize(args.directory, args.confirm, args.focus)
    with (args.directory / "summary.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print(len(results), "cases,", len(results)*10, "checked solves, worst error",
          max(r["max_abs_diff"] for r in results))
