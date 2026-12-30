"""Offline replay of an eight-core mixed-boundary experiment. Standard library only."""
import argparse
import csv
from itertools import product
from math import isfinite
from pathlib import Path
from statistics import mean, median, quantiles

from mixed_hybrid_run import JOBS, LAYOUTS, NODES, RANKS, RECORDS, WORKERS, plan

SUMMARY = ("N steps layout ranks threads blocks median_ms p90_ms transfer_ms ratio_1x8 "
           "ratio_dddd exchange_ms halo_wait_ms step_wait_ms imbalance rank_imbalance "
           "profile_ratio max_current max_previous").split()
ROTATION = ("N ranks threads rotated_ratio rotated_faster exchange_delta_ms "
            "step_wait_delta_ms imbalance_delta_pct slower_than_dddd").split()


def read(source, header):
    with source.open(newline="") as file:
        reader = csv.DictReader(file, strict=True)
        if reader.fieldnames != header:
            raise ValueError(f"bad header in {source}")
        rows = []
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"bad column count in {source}")
            for field in header:
                if field in ("layout", "mode"):
                    continue
                if field.endswith(("_s","_busy")) or field in RECORDS[-4:]:
                    row[field] = float(row[field])
                else:
                    row[field] = int(row[field])
                if not isfinite(row[field]) or row[field] < 0:
                    raise ValueError(f"invalid {field} at {source}:{reader.line_num}")
            rows.append(row)
        return rows


def expect(row, **values):
    if any(row[key] != value for key, value in values.items()):
        raise ValueError(f"unexpected record {row}, expected {values}")


def worker_totals(rows, block, p, n, layout, cpus, elapsed):
    threads = 8//p
    for i, row in enumerate(rows):
        rank, thread = divmod(i, threads)
        base, extra = divmod(n+1, p)
        owned = base+(rank < extra)
        first = rank*base+min(rank, extra)
        base, extra = divmod(owned, threads)
        expect(row, block=block, ranks=p, N=n, layout=layout, rank=rank, thread=thread,
               cpu=cpus[i], first=first+thread*base+min(thread, extra), rows=base+(thread < extra))
        if bool(row["exchange_s"]) != (p > 1 and thread == 0):
            raise ValueError("exchange time belongs only to a communicating primary thread")
        if ((p == 1 or threads == 1) and row["halo_wait_s"]) or (threads == 1 and row["step_wait_s"]):
            raise ValueError("unexpected barrier time")
        if row["compute_s"] <= 0 or sum(row[k] for k in WORKERS[-4:]) > elapsed+1e-6:
            raise ValueError("worker durations inconsistent with diagnostic advance")
    work = [r["compute_s"] for r in rows]
    means = [mean(work[i:i+threads]) for i in range(0,8,threads)]
    waits = [r["halo_wait_s"] for r in rows if r["thread"]]
    return dict(exchange_ms=1000*max(r["exchange_s"] for r in rows),
                halo_wait_ms=1000*mean(waits) if waits else 0,
                step_wait_ms=1000*mean(r["step_wait_s"] for r in rows),
                imbalance=max(work)/mean(work), rank_imbalance=max(means)/mean(means))


def load(source):
    jobs = read(source/"jobs.csv", JOBS)
    records = read(source/"records.csv", RECORDS)
    workers = read(source/"workers.csv", WORKERS)
    if (len(jobs), len(records), len(workers)) != (48,480,3840):
        raise ValueError("expected 48 jobs, 480 cases and 3840 workers")
    cpus = [row["cpu"] for row in workers[:8]]
    if len(set(cpus)) != 8:
        raise ValueError("duplicate worker CPU")
    samples = {}
    j = i = 0
    for block, order, profile_first, cases in plan():
        for pos, p in enumerate(order, 1):
            job = jobs[j]
            j += 1
            expect(job, block=block, position=pos, ranks=p, threads=8//p)
            if not (1 <= job["attempt"] <= 30 and job["mean_busy"] <= .05
                    and job["mean_busy"] <= job["peak_busy"]+1e-12 and job["peak_busy"] <= .25):
                raise ValueError("invalid load gate")
            for slot, (n, layout) in enumerate(cases, 1):
                rec = records[i]
                expect(rec, block=block, position=pos, slot=slot, ranks=p, threads=8//p,
                       N=n, steps=96, layout=layout, profile_first=profile_first)
                if not (0 < rec["advance_s"] <= rec["total_s"] <= job["job_s"]
                        and 0 < rec["profile_s"] <= job["job_s"]
                        and max(rec[x] for x in RECORDS[-4:]) <= 1e-12):
                    raise ValueError("invalid elapsed times or two-layer mismatch")
                rec.update(worker_totals(workers[8*i:8*i+8], block,p,n,layout,cpus,rec["profile_s"]))
                samples[n,layout,p,block] = rec
                i += 1
    return samples


def write(path, header, rows):
    with path.open("w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header)
        out.writerows(rows)


def report(source, output):
    s = load(source)
    blocks = range(1,13)
    summary, rotated = [], []
    for n, label, p in product(NODES, LAYOUTS, RANKS):
        rows = [s[n,label,p,b] for b in blocks]
        times = [r["advance_s"]*1000 for r in rows]
        vs_fixed = [r["advance_s"]/s[n,"DDDD",p,r["block"]]["advance_s"] for r in rows]
        summary.append([n,96,label,p,8//p,len(rows),median(times),
                        quantiles(times,n=10,method="inclusive")[-1],
                        1000*median(r["total_s"] for r in rows),
                        median(r["advance_s"]/s[n,label,1,r["block"]]["advance_s"] for r in rows),
                        median(vs_fixed),
                        *(median(r[k] for r in rows) for k in SUMMARY[11:16]),
                        median(r["profile_s"]/r["advance_s"] for r in rows),
                        max(max(r["max_current"],r["profile_current"]) for r in rows),
                        max(max(r["max_previous"],r["profile_previous"]) for r in rows)])
        if label == "DRNR":
            pairs = [(s[n,"RNDR",p,b], s[n,label,p,b]) for b in blocks]
            ratios = [a["advance_s"]/d["advance_s"] for a,d in pairs]
            rotated.append([n,p,8//p,median(ratios),sum(r < 1 for r in ratios),
                            *(median(a[k]-d[k] for a,d in pairs) for k in ("exchange_ms","step_wait_ms")),
                            100*median(a["imbalance"]-d["imbalance"] for a,d in pairs),
                            sum(r > 1 for r in vs_fixed)])
    output.mkdir(parents=True,exist_ok=True)
    write(output/"summary.csv",SUMMARY,summary)
    write(output/"rotation.csv",ROTATION,rotated)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    report(args.source,args.output)
