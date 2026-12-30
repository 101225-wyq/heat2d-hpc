"""Validate four interleaved schedules and report tails separately from barrier diagnostics."""
import argparse
import csv
from pathlib import Path
from statistics import median, quantiles

from balance_report import save
from jitter_report import check_load
from selection_report import read_campaign
from stability_run import mad
from tail_run import batches, MODES, METRICS, JOBS, CONFIRM, FRONT, FRONT_MODES
from wave_report import COMMON, p90, savings, verify

HEADERS = {
    "summary": COMMON + ("mode n median_ms p90_ms p95_ms mad_ms mad_ratio p90_gap_ms "
                         "worst_ms batch_mad_ms involuntary major").split(),
    "effects": COMMON + ("candidate wins lower_median_batches lower_p90_batches "
                         "paired_saving median_saving p90_saving p95_saving").split(),
    "batch": COMMON + "batch mode median_ms p90_ms mad_ms".split(),
    "profile": COMMON + ("mode n exchange_ms primary_ms primary_wait_ms worker_ms worker_wait_ms "
                         "primary_bulk_ms primary_edge_ms edge_exchange_ms blocks "
                         "max_barrier_ms worker_bulk_ms worker_edge_ms").split(),
}


def phases(trial, rows):
    phase, _, _, ny, steps, ranks, team, _, _, mode = trial
    if phase == "time":  # verify() rejects any counters inside ordinary timing rounds.
        return ()
    # The measured grids are all large enough to allow the full requested depth.
    if ny//ranks//team < 19:
        raise ValueError("unexpected small strip in depth comparison")
    remaining = steps - 4
    depth = {"blend": 2, "early": 2, "tile4": 4, "tile8": 8, "front4": 4, "front8": 8}[mode]
    blocks = remaining//depth + ((remaining % depth)//2).bit_count()
    for row in rows:
        bulk, edge, mpi, count, peak, worker_bulk, worker_edge = row[12:]
        if (count != blocks or min(bulk, edge, peak, worker_bulk, worker_edge) <= 0 or
                bulk+edge > row[8]+1e-6 or worker_bulk+worker_edge > row[10]+1e-6 or
                peak > max(bulk,edge,(team-1)*max(worker_bulk,worker_edge))+1e-6 or
                mpi > row[6]+1e-6 or (mpi == 0) != (mode in ("early","front4","front8"))):
            raise ValueError("inconsistent temporal block or barrier totals")
    # Max over all individual barrier waits on all ranks. The other phase
    # clocks are rank means. Counts exclude the four probe steps and odd tail.
    return tuple(blocks if i == 15 else 1000*max(r[i] for r in rows) if i == 16 else
                 1000*sum(r[i] for r in rows)/ranks for i in range(12,19))


def block(folder, jobs, modes=MODES):
    with (folder/"metrics.csv").open(newline="") as f:
        metrics = csv.reader(f)
        if next(metrics, []) != METRICS:
            raise ValueError("wrong tail metrics header")

        def check(trace, trial, seconds):
            return verify(trace, trial, seconds, metrics, fields=METRICS, extra=phases)
        result = read_campaign(folder, lambda: jobs, modes, check, trace_first=True)
        if next(metrics, None) is not None:
            raise ValueError("extra rank data")
        return result


def p95(values):
    return quantiles(values, n=20, method="inclusive")[-1]


def summarize(root, confirm=False, front=False):
    modes = FRONT_MODES if front else MODES
    tables = {k: [] for k in HEADERS if not confirm or k != "profile"}
    records, loads = [], []
    for name, jobs in batches(confirm, front):
        folder = root/name
        loads.extend(check_load(folder, "spread", jobs))
        records.append((name, *block(folder, jobs, modes)))
    if any(a["started"]+a["duration"] > b["started"] for a,b in zip(loads,loads[1:])):
        raise ValueError("overlapping launches")
    for job in (FRONT if front else CONFIRM if confirm else JOBS):
        series = {m: [] for m in modes}
        usage = {m: [] for m in modes}
        profile = {m: [] for m in modes}
        by_batch = {m: [] for m in modes}
        for name, runs, info in records:
            key = (name[-1], *job)
            for m in modes:
                if not runs:
                    profile[m].extend(info[key,"diagnose",m])
                    continue
                times = [1000*x for x in runs[key][m]]
                series[m].extend(times)
                usage[m].extend(info[key,"time",m])
                pair = (median(times), p90(times))
                by_batch[m].append(pair)
                tables["batch"].append((*job,name,m,*pair,mad(times)*pair[0]))
        old = series["blend"]
        for m, t in series.items():
            med = median(t)
            centers = [v[0] for v in by_batch[m]]
            tables["summary"].append((*job,m,len(t),med,p90(t),p95(t),mad(t)*med,mad(t),
                                      p90(t)-med,max(t),mad(centers)*median(centers),
                                      sum(v[5] for v in usage[m]),sum(v[7] for v in usage[m])))
            if not confirm:
                cols = list(zip(*profile[m], strict=True))
                tables["profile"].append((*job,m,len(profile[m]),*(median(c) for c in cols[9:])))
            if m != "blend":
                better = [sum(y[i]<x[i] for x,y in zip(by_batch["blend"],by_batch[m],strict=True))
                          for i in range(2)]
                tables["effects"].append((*job,m,sum(y<x for x,y in zip(old,t,strict=True)),*better,
                                          savings(old,t),1-med/median(old),1-p90(t)/p90(old),
                                          1-p95(t)/p95(old)))
    return tables, loads


def store(output, prefix, tables, loads):
    output.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        save(output/(prefix+name+".csv"), HEADERS[name], rows)
    for row in tables["effects"]:
        print(*row[:6], f"wins={row[6]} paired={row[9]:+.2%} p90={row[11]:+.2%}")
    print("max pre_busy other_busy cpu_stall", *(max(r[k] for r in loads)
          for k in ("pre_busy","other_busy","cpu_stall")), "swap", sum(r["swap_pages"] for r in loads))


def report(root, output):
    for f in ("topology.json", "binary.txt"):
        if (root/"main"/f).read_bytes() != (root/"confirm"/f).read_bytes():
            raise ValueError(f"changed {f}")
    stamp = (root/"main/binary.txt").read_text().strip().split(",")
    if len(stamp) != 3 or any(int(x) <= 0 for x in stamp):
        raise ValueError("invalid binary identity")
    main, confirm = [summarize(root/s,s=="confirm") for s in ("main","confirm")]
    last = main[1][-1]
    if last["started"] + last["duration"] > confirm[1][0]["started"]:
        raise ValueError("confirmation did not follow main measurement")
    front = summarize(root/"front", front=True)
    if (root/"main/topology.json").read_bytes() != (root/"front/topology.json").read_bytes():
        raise ValueError("changed front topology")
    if confirm[1][-1]["started"] + confirm[1][-1]["duration"] > front[1][0]["started"]:
        raise ValueError("front study overlaps prior measurement")
    for prefix, result in zip(("", "confirm-", "front-"), (main, confirm, front)):
        store(output, prefix, *result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report(args.directory, args.output)
