"""Reconstruct additive rank-zero and launcher intervals for six-case queues."""
import argparse
import csv
import json
from math import isfinite
from pathlib import Path
from statistics import mean, median, quantiles

from balance_report import save
from batch_run import BATCHES, CASES, NX, NY, STEPS, RANKS, TEAM, schedule

PHASES = "launch_ms init_ms setup_ms prepare_ms solve_ms gather_ms check_ms finalize_ms exit_ms".split()
LIFETIME = ("launch_ms", "init_ms", "setup_ms", "finalize_ms", "exit_ms")
KEY = ["block", "slot", "batch"]
HEADER = {
    "cases": KEY + ["case", "first_in_job"] + PHASES[3:7],
    "jobs": KEY + ["first_case", "total_ms"] + PHASES,
    "groups": KEY + ["total_ms", "lifetime_ms", "without_check_ms"] + PHASES,
    "summary": "batch blocks jobs median_ms p90_ms cases_per_s mean_ms".split() + PHASES,
    "pairs": "block batch first direct_ms reused_ms saved_ms speedup lifetime_saved_ms".split(),
    "effects": ("batch order n wins median_saved_ms median_speedup median_delta_ms "
                "p90_delta_ms mean_saved_ms mean_lifetime_saved_ms loo_min_ms loo_max_ms").split(),
}


def expect(rows, tag, width):
    row = next(rows, [])
    if len(row)!=width or row[0]!=tag:
        raise ValueError(f"missing or malformed {tag} record")
    return row


def read_job(rows, cpus, key, first):
    batch = key[2]
    start, end = map(int, expect(rows, "launch", 3)[1:])
    job = list(map(int, expect(rows, "job", 10+len(cpus))[1:]))
    if job[:5]!=[NX, NY, STEPS, first, batch] or job[9:]!=cpus:
        raise ValueError("incorrect job parameters or thread placement")
    entry, init, setup, finalized = job[5:9]
    points = [start, entry, init, setup]
    cases = []
    for i in range(first, first+batch):
        row = expect(rows, "case", 8)
        if int(row[1])!=i or not float(row[6])==float(row[7])==0:
            raise ValueError("incorrect case order or two-layer difference")
        points.extend(map(int, row[2:6]))
        times = [b-a for a,b in zip(points[-5:-1], points[-4:], strict=True)]
        cases.append([*key, i, int(i==first), *(x/1e6 for x in times)])
    points.extend([finalized, end])
    durations = [b-a for a,b in zip(points[:-1], points[1:], strict=True)]
    if start<=0 or any(d<=0 for d in durations):
        raise ValueError("non-increasing timestamps")
    middle = [sum(durations[3+k:-2:4]) for k in range(4)]
    phases = durations[:3]+middle+durations[-2:]
    if sum(phases)!=end-start:
        raise ValueError("job duration does not close")
    return start, end, phases, cases


def parse(rows, cpus):
    if (len(cpus)!=RANKS*TEAM or any(type(x)!=int or x<0 for x in cpus)
            or len(set(cpus))!=len(cpus)):
        raise ValueError("invalid front CPUs")
    groups, jobs, cases = [], [], []
    previous = 0
    for key in schedule():
        block, slot, batch = key
        row = expect(rows, "group", 9)
        attempt, swap = int(row[4]), int(row[8])
        busy, peak, other = map(float, row[5:8])
        if (tuple(map(int, row[1:4]))!=key or not 1<=attempt<=60 or swap!=0 or
                not 0<=busy<=.05 or not busy<=peak<=.25 or not 0<=other<=1):
            raise ValueError(f"invalid order, swap or load in block {block}, slot {slot}")
        totals = [0]*len(PHASES)
        for first in range(1, CASES+1, batch):
            start, end, phases, samples = read_job(rows, cpus, key, first)
            if first==1:
                if start<=previous:
                    raise ValueError("overlapping queues")
                begin = start
            elif start!=previous:
                raise ValueError("unaccounted gap or overlap between launches")
            previous = end
            totals = [a+b for a,b in zip(totals, phases, strict=True)]
            jobs.append([*key, first, (end-start)/1e6, *(x/1e6 for x in phases)])
            cases.extend(samples)
        if sum(totals)!=previous-begin:
            raise ValueError("queue duration does not close")
        group = dict(zip(KEY, key, strict=True))
        group.update(zip(PHASES, (x/1e6 for x in totals), strict=True))
        group["total_ms"] = (previous-begin)/1e6
        group["lifetime_ms"] = sum(group[k] for k in LIFETIME)
        group["without_check_ms"] = group["total_ms"]-group["check_ms"]
        if not all(isfinite(v) and v>0 for v in group.values()):
            raise ValueError("invalid durations")
        groups.append(group)
    if next(rows, None) is not None:
        raise ValueError("extra records")
    return groups, jobs, cases


def read(source):
    topology = json.loads((source/"topology.json").read_text())
    if not isinstance(topology,list) or len(topology)<16 or any(
            not isinstance(core,list) or not core for core in topology):
        raise ValueError("missing topology")
    with (source/"raw.csv").open(newline="") as f:
        return parse(csv.reader(f), [core[0] for core in topology[:RANKS*TEAM]])


def p90(values):
    return quantiles(values, n=10, method="inclusive")[-1]


def compare(groups):
    summary, pairs, effects = [], [], []
    direct = {g["block"]: g for g in groups if g["batch"]==1}
    for batch in BATCHES:
        subset = [g for g in groups if g["batch"]==batch]
        times = [g["total_ms"] for g in subset]
        summary.append([batch, len(subset), len(subset)*CASES//batch, median(times),
                        p90(times), CASES*1000/median(times), mean(times),
                        *(mean(g[k] for g in subset) for k in PHASES)])
        if batch==1:
            continue
        for g in subset:
            ref = direct[g["block"]]
            a, b = ref["total_ms"], g["total_ms"]
            pairs.append([g["block"], batch, 1 if ref["slot"]<g["slot"] else batch,
                          a, b, a-b, a/b, ref["lifetime_ms"]-g["lifetime_ms"]])
        for order in ("all", 1, batch):
            values = [p for p in pairs if p[1]==batch and (order=="all" or p[2]==order)]
            a, b, delta, speedup, lifetime = zip(*(p[3:] for p in values), strict=True)
            loo = [median(a[:i]+a[i+1:])-median(b[:i]+b[i+1:]) for i in range(len(a))]
            effects.append([batch, order, len(a), sum(x>0 for x in delta), median(delta),
                            median(speedup), median(a)-median(b), p90(a)-p90(b),
                            mean(delta), mean(lifetime), min(loo), max(loo)])
    return summary, pairs, effects


def report(source, output):
    groups, jobs, cases = read(source)
    summary, pairs, effects = compare(groups)
    output.mkdir(parents=True, exist_ok=True)
    save(output/"groups.csv", HEADER["groups"],
         [[g[k] for k in HEADER["groups"]] for g in groups])
    for name, rows in (("cases",cases), ("jobs",jobs), ("summary",summary),
                       ("pairs",pairs), ("effects",effects)):
        save(output/(name+".csv"), HEADER[name], rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report(args.source, args.output)
