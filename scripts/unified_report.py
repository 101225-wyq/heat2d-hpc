"""Audit the matched raw data before attributing wall time to any MPI phase."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import median, mean

from omp_scale_run import PARALLEL, SERIAL, FIELDS
from unified_run import MPI_FIELDS, MPI_NAMES, schedule


def read(path, header):
    with path.open(newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != header:
            raise ValueError(f"bad schema: {path}")
        for r in reader:
            if None in r or None in r.values():
                raise ValueError(f"malformed row: {path}")
            t, error = float(r["seconds"]), float(r["max_abs_diff"])
            tolerance = 0 if r["variant"] in ("halo", "stream") else 1e-12
            if not math.isfinite(t) or t <= 0 or not 0 <= error <= tolerance:
                raise ValueError(f"invalid time or error: {r}")
            yield r


def audit(folder, confirm):
    groups = json.loads((folder / "siblings.json").read_text())
    cpus = [cpu for group in groups for cpu in group]
    if len(set(cpus)) != len(cpus) or any(type(cpu) is not int or cpu < 0 for cpu in cpus):
        raise ValueError("invalid siblings")
    local, mpi = {}, {}
    for kind, n, steps, team in schedule(groups, confirm):
        p = len(team)
        names = {"mpi": MPI_NAMES, "serial": SERIAL, "omp": PARALLEL}[kind]
        for trial in range(1, 6):
            for index in range(len(names)):
                key = n, p, names[(trial + index) % len(names)], trial
                if kind == "mpi":
                    for rank, cpu in enumerate(team):
                        mpi[key, rank] = steps, index+1, cpu, n//p + (rank < n%p)
                else:
                    local[key] = steps, index+1, "|".join(map(str, team))
    samples, ranks = {}, {}
    for r in read(folder / "local.csv", FIELDS):
        key = int(r["n"]), int(r["threads"]), r["variant"], int(r["repeat"])
        if local.pop(key, None) != (int(r["steps"]), int(r["position"]), r["cpus"]):
            raise ValueError(f"unexpected serial/OpenMP record {key}")
        samples[key] = float(r["seconds"]), float(r["max_abs_diff"])
    for r in read(folder / "ranks.csv", MPI_FIELDS):
        key = int(r["n"]), int(r["p"]), r["variant"], int(r["repeat"])
        rank = int(r["rank"])
        if mpi.pop((key, rank), None) != tuple(int(r[k]) for k in ("steps", "position", "cpu", "rows")):
            raise ValueError(f"unexpected MPI record {key} rank {rank}")
        if int(r["iterations"]) != (512 if key[2] == "halo" else int(r["steps"])):
            raise ValueError(f"wrong iteration count {key}")
        total, x, c = (float(r[k]) for k in ("seconds", "exchange_s", "compute_s"))
        if key[2] == "profile":
            if not (x > 0 and c > 0 and x+c <= total + 1e-12):
                raise ValueError(f"bad MPI time balance {key}")
        elif x != 0 or c != 0:
            raise ValueError(f"unexpected instrumentation {key}")
        ranks.setdefault(key, {})[rank] = total, x, c, float(r["max_s"]), float(r["max_abs_diff"])
    if local or mpi:
        raise ValueError(f"incomplete data, missing {len(local)} local and {len(mpi)} rank rows")
    for key, trial in ranks.items():
        slow = max(row[0] for row in trial.values())
        if any(row[3] != slow or row[4] != trial[0][4] for row in trial.values()):
            raise ValueError(f"inconsistent MPI_MAX or field errors {key}")
        samples[key] = slow, trial[0][4]
    return groups, samples, ranks


def breakdown(n, steps, p, samples, ranks):
    records = []
    for trial in range(1, 6):
        group = ranks[n, p, "profile", trial]
        rank = max(sorted(group), key=lambda k: group[k][0])
        total, exchange, compute, _, _ = group[rank]
        records.append((total, trial, rank, exchange, compute, group))
    # Select a real run by the middle MPI_MAX. Keep all components on that
    # same rank; the largest component times may belong to different ranks.
    total, trial, rank, x, c, group = sorted(records)[2]
    fractions = [r[3] / r[0] for r in records]
    halo = median(samples[n, p, "halo", i][0] for i in range(1, 6))
    regular = median(samples[n, p, "mpi_simd", i][0] for i in range(1, 6))
    return dict(n=n, steps=steps, p=p, profile_s=total, exchange_s=x, compute_s=c,
                other_s=max(0, total-x-c), exchange_fraction=x/total, repeat=trial, rank=rank,
                fraction_min=min(fractions), fraction_max=max(fractions),
                fraction_median=median(fractions), mean_rank_exchange_s=mean(r[1] for r in group.values()),
                mean_rank_compute_s=mean(r[2] for r in group.values()),
                exchange_us_per_step=x*1e6/steps, halo_only_us=halo*1e6/512,
                payload_bytes_per_step=2*(p-1)*(n+2)*8,
                profile_to_regular=total/regular)


def summarize(folder, confirm=False):
    groups, samples, ranks = audit(folder, confirm)
    rows, phases = [], []
    for kind, n, steps, team in schedule(groups, confirm):
        p = len(team)
        base = median(samples[n, 1, "auto256_blocked8", i][0] for i in range(1, 6))
        plain = median(samples[n, 1, "auto256", i][0] for i in range(1, 6))
        if kind == "mpi":
            phases.append(breakdown(n, steps, p, samples, ranks))
        for v in {"serial": SERIAL, "omp": PARALLEL[:-1], "mpi": MPI_NAMES[:2]}[kind]:
            series, errors = zip(*(samples[n, p, v, i] for i in range(1, 6)))
            sec = median(series)
            name = "omp_" + v if kind == "omp" and v != "omp" else v
            rows.append(dict(n=n, steps=steps, p=p, variant=name, median_s=sec,
                             min_s=min(series), max_s=max(series), speedup=base/sec,
                             efficiency=base/sec/p if kind != "serial" else None,
                             glups=n*n*steps/sec/1e9, serial_s=base, max_abs_diff=max(errors),
                             vs_plain_serial=plain/sec))
    return rows, phases


def report(folder, confirm):
    rows, phases = summarize(folder, confirm)
    for name, values in (("summary", rows), ("phases", phases)):
        with (folder / (name + ".csv")).open("w", newline="") as f:
            writer = csv.DictWriter(f, values[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(values)
    print(len(rows)*5, "timed solves,", len(phases)*5,
          "profiled solves and the same count each of halo loops and streams")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    try:
        report(args.directory, args.confirm)
    except (OSError, ValueError) as err:
        parser.error(str(err))
