"""Replay the fixed-interior wall and assembly experiment. Standard library only."""
import argparse
from collections import defaultdict
import csv
import gzip
from math import ceil
from pathlib import Path
from statistics import mean, median

from direction_report import table
from material_reduce_report import numbers, require, take
from material_reduce_verify import validate
from material_wall_run import ARMS, HEADERS, LAYOUTS, POLICIES, SIZES, schedule


def rows(data, name, headers=HEADERS):
    path = data/(name+".csv")
    f = gzip.open(data/"calls.csv.gz", "rt", newline="") if name == "calls" else path.open(newline="")
    with f:
        reader = csv.DictReader(f)
        require(reader.fieldnames == headers[name], name)
        for row in reader:
            require(None not in row and all(row.values()), name)
            yield row


def trial(samples, calls, key, count, probe, dt, operator_study=False):
    sample = take(samples, key+(count, 48//count, probe))
    v = numbers(sample, 7)
    require(v["dt"] == dt and v["seconds"] > 0, "input or elapsed")
    require(max(v["max_current"], v["max_previous"]) <= 1e-12, "two layers")
    ranks = []
    immutable = operator_study and key[1].endswith("-operator")
    reuse = operator_study or key[1] in ("four-reuse", "four-wall-reuse")
    for rank in range(4):
        rank_calls = []
        for i in range(count):
            c = numbers(take(calls, key+(probe, rank, i+1)), 7)
            require(0 < c["elapsed"] <= c["total"], "call duration")
            if probe:
                require(c["hit"] == int(immutable or (reuse and i > 0)), "cache decision")
                if operator_study:
                    require((c["build"] > 0) == (immutable and i == 0), "operator build")
                    require((c["compare"] > 0) == (not immutable and rank == 0 and i > 0)
                            and c["compare"] <= c["setup"], "map comparison")
                require((c["boundary"] > 0) == (rank in (0, 3)), "physical row ownership")
                require(0 <= c["boundary"] <= c["compute"] and c["cpu"] > 0, "row/CPU clocks")
                phases = [c[k] for k in ("agree", "setup", "compute", "halo", "reduce")]
                require(min(phases) > 0 and sum(phases)+c.get("build", 0) <= c["elapsed"]+1e-8, "phase timing")
            else:
                require(all(c[k] == 0 for k in c if k not in ("total", "elapsed")), "instrumented formal run")
            rank_calls.append(c)
        total = rank_calls[0]["total"]
        require(all(c["total"] == total for c in rank_calls) and
                sum(c["elapsed"] for c in rank_calls) <= total+1e-8, "rank total")
        ranks.append(rank_calls)
    require(max(r[0]["total"] for r in ranks) == v["seconds"], "slowest rank")
    return v["seconds"]*1000, ranks


def stats(formal, diagnostic):
    elapsed, cold = formal
    timed, ranks = diagnostic
    # Compute a per-call maximum first; different calls can have different
    # slowest ranks. Their sum must not be used as the end-to-end time.
    span = [max(x["elapsed"] for x in call)*1000 for call in zip(*cold)]
    values = dict(elapsed=elapsed, first_ms=span[0], probe_delta_pct=100*(timed/elapsed-1))
    if len(span) > 1:
        values["later_ms"] = mean(span[1:])
    phases = ("agree", "setup", "compute", "boundary", "cpu", "halo", "reduce")
    per_rank = [{k: sum(c[k] for c in r) for k in phases} for r in ranks]
    for k in phases:
        if k == "boundary":
            values["boundary_us"] = 1e6*mean(per_rank[p][k] for p in (0, 3))
        else:
            values[k+"_ms"] = 1000*mean(r[k] for r in per_rank)
    for k in ("compute", "cpu"):
        outer = mean(per_rank[p][k] for p in (0, 3))
        inner = mean(per_rank[p][k] for p in (1, 2))
        values["outer_"+k+"_pct"] = 100*(outer/inner-1)
    values["first_setup_ms"] = 1000*mean(r[0]["setup"] for r in ranks)
    if len(span) > 1:
        values["later_setup_ms"] = 1000*mean(c["setup"] for r in ranks for c in r[1:])
    if "compare" in ranks[0][0]:
        values["compare_us"] = 1e6*mean(c["compare"] for c in ranks[0][1:])
        values["build_ms"] = 1000*mean(r[0]["build"] for r in ranks)
        values["later_agree_ms"] = 1000*mean(c["agree"] for r in ranks for c in r[1:])
    return values, per_rank


def summarize(data, study=None):
    if study is None:
        arms, headers, plan, policies = ARMS, HEADERS, schedule, POLICIES
    else:
        arms, headers, plan, policies = study
    dt = validate(data, policies)
    pins = next(line for line in (data/"environment.txt").read_text().splitlines()
                if line.startswith("CPUs ")).split()[1:5]
    require(len(set(pins)) == 4, "four CPU ids")
    streams = {name: rows(data, name, headers) for name in headers}
    groups, workers = defaultdict(list), defaultdict(list)
    for block, slot, arm, shift, cases in plan():
        cpu = pins[shift:]+pins[:shift]
        load = take(streams["load"], (block, slot, arm, *cpu))
        require(1 <= int(load["attempt"]) <= 30 and 0 <= float(load["mean"]) <= .05 and
                float(load["mean"]) <= float(load["peak"]) <= .25, "idle gate")
        count = 1 if arm.startswith("one-") else 16 if arm.startswith("sixteen-") else 4
        for n, layout in cases:
            key = (block, arm, n, layout)
            samples = [trial(streams["samples"], streams["calls"], key, count, p, dt[n, layout], study is not None)
                       for p in (0, 1)]
            values, per_rank = stats(*samples)
            groups[n, layout, arm].append(values)
            for p, record in enumerate(per_rank):
                workers[n, layout, arm, p].append(record)
    for name, stream in streams.items():
        require(next(stream, None) is None, ("trailing records", name))
    results, details = [], []
    for n in SIZES:
        for layout in LAYOUTS:
            def times(arm):
                return [q["elapsed"] for q in groups[n, layout, arm]]

            for arm in arms:
                values = groups[n, layout, arm]
                t = times(arm)
                base = times(arm.split("-")[0]+("-reuse" if study else "-compact"))
                require(len(values) == 12, "repetitions")
                result = dict(n=n, layout=layout, arm=arm, median_ms=median(t),
                              p90_ms=sorted(t)[ceil(.9*len(t))-1],
                              speedup=median(base)/median(t), effect_pct=100*(1-median(t)/median(base)),
                              wins=sum(x<y for x, y in zip(t, base)),
                              paired_pct=100*median(1-x/y for x, y in zip(t, base)),
                              batch1_ms=median(t[:6]), batch2_ms=median(t[6:]),
                              first_ms=median(v["first_ms"] for v in values),
                              later_ms="", later_setup_ms="")
                for k in values[0]:
                    if k != "elapsed":
                        result[k] = median(q[k] for q in values)
                results.append(result)
                for rank in range(4):
                    r = workers[n, layout, arm, rank]
                    details.append(dict(n=n, layout=layout, arm=arm, rank=rank,
                                        **{k+"_ms": 1000*median(x[k] for x in r) for k in r[0]}))
    return {"summary": table(results), "workers": table(details)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("evidence/material-wall"))
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for name, content in summarize(args.data).items():
        path = args.data/(name+".csv")
        if args.write:
            path.write_bytes(content.encode())
        require(path.read_bytes() == content.encode(), name)
    print("432 formal + 432 diagnostic runs, 10368 rank calls, 36 groups verified")
