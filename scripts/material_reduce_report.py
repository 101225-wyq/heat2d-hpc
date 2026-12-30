"""Replay all per-rank steps on one Linux clock. No scientific Python dependencies."""
import argparse
import csv
import gzip
from collections import defaultdict
from math import ceil, isfinite
from pathlib import Path
from statistics import mean, median

from direction_report import table
from material_reduce_run import HEADERS, LAYOUTS, POLICIES, SIZES, schedule


def require(ok, context):
    if not ok:
        raise ValueError(f"invalid material MPI record: {context}")


def records(data, kind):
    if kind == "steps":
        source = gzip.open(data/"steps.csv.gz", "rt", newline="")
    else:
        source = (data/(kind+".csv")).open(newline="")
    with source:
        reader = csv.DictReader(source)
        require(reader.fieldnames == HEADERS[kind], kind)
        for row in reader:
            require(None not in row and all(row.values()), kind)
            yield row


def take(stream, key):
    row = next(stream, None)
    require(row is not None and list(row.values())[:len(key)] == list(map(str, key)), key)
    return row


def numbers(row, start):
    values = {k: float(row[k]) for k in list(row)[start:]}
    require(all(isfinite(v) and v >= 0 for v in values.values()), "negative/nonfinite")
    return values


def analyse(ranks, events, deferred):
    # Timestamps are local observations, in ns on the same monotonic clock.
    totals, checks = [], []
    for p, steps in enumerate(events):
        require(all(a < b < c <= d for a, b, c, d in steps), "event duration")
        require(all(x[3] <= y[0] for x, y in zip(steps, steps[1:])), "time reversal")
        for j, k in enumerate(("halo", "compute", "reduce")):
            value = sum(t[j+1]-t[j] for t in steps)
            require(abs(value-ranks[p][k]*1e9) < 0.1, ("phase", k))
        require((ranks[p]["checkpoint"] > 0) == deferred, "checkpoint")
        require(sum(v for k, v in ranks[p].items() if k != "seconds") <= ranks[p]["seconds"]+1e-8,
                "overlapping local phases")
    late, leads = [0]*4, [0]*4
    for i, step in enumerate(zip(*events), 1):
        compute = [c-b for a, b, c, d in step]
        totals.append(100*(max(compute)/mean(compute)-1))
        check = not deferred or i % 8 == 0
        require(all((d > c) == check for a, b, c, d in step), "reduction schedule")
        if not check:
            continue
        arrived = [r[2] for r in step]
        latest = max(arrived)
        require(min(r[3] for r in step) >= latest, "incompatible clock domains")
        early, last = arrived.index(min(arrived)), arrived.index(latest)
        for p in range(4):
            leads[p] += latest-arrived[p]
        late[last] += 1
        skew = latest-min(arrived)
        start = step[last][1]-step[early][1]
        work = compute[last]-compute[early]
        require(start+work == skew, "skew decomposition")
        checks.append((skew, start, work, int(compute[last] == max(compute)),
                       max(r[3] for r in step)-latest))
    calls = len(checks)
    for i, r in enumerate(ranks):
        r["lead"] = leads[i]/1e9
        r["after"] = max(0., r["reduce"]-r["lead"])
        r["late"] = late[i]
    result = {k+"_ms": 1000*mean(r[k] for r in ranks) for k in ranks[0] if k not in ("seconds", "late")}
    result["coord_ms"] = sum(result[k+"_ms"] for k in ("halo", "reduce", "checkpoint"))
    result["lead_pct"] = 100*result["lead_ms"]/result["reduce_ms"]
    result["overload_pct"] = mean(totals)
    result["last_slowest_pct"] = 100*sum(r[3] for r in checks)/calls
    for col, k in enumerate(("spread", "start_gap", "work_gap", None, "tail")):
        if k:
            result[k+"_us"] = mean(x[col] for x in checks)/1000
    result["outer_pct"] = 100*((ranks[0]["compute"]+ranks[3]["compute"]) /
                                (ranks[1]["compute"]+ranks[2]["compute"])-1)
    return result


def collect(data, dt):
    streams = {k: records(data, k) for k in HEADERS}
    groups, workers = defaultdict(list), defaultdict(list)
    env = (data/"environment.txt").read_text().splitlines()
    cpus = next(line for line in env if line.startswith("CPUs ")).split()[1:5]
    require(len(set(cpus)) == 4, "CPU set")
    for block, slot, policy, shift, cases in schedule():
        pins = cpus[shift:] + cpus[:shift]
        load = take(streams["load"], (block, slot, policy, *pins))
        require(1 <= int(load["attempt"]) <= 30 and 0 <= float(load["mean"]) <= .05 and
                float(load["mean"]) <= float(load["peak"]) <= .25, "idle gate")
        for n, layout in cases:
            key = (block, policy, n, layout)
            samples = []
            for trace in (0, 1):
                row = take(streams["samples"], key+(48,))
                v = numbers(row, 5)
                require(v["trace"] == trace and v["dt"] == dt[n, layout] and v["seconds"] > 0,
                        "matched inputs")
                require(max(v["max_current"], v["max_previous"]) <= 1e-12, "serial comparison")
                if not trace:
                    require(all(v[k] == 0 for k in HEADERS["samples"][8:15]), "phase in timed run")
                samples.append(v)
            ranks, events = [], []
            for p in range(4):
                ranks.append(numbers(take(streams["ranks"], key+(p,)), 5))
                events.append([tuple(map(int, list(take(streams["steps"], key+(p, t)).values())[-4:]))
                               for t in range(1, 49)])
            slow = max(ranks, key=lambda row: row["seconds"])
            require(all(samples[1][k] == v for k, v in slow.items() if k != "checkpoint"), "slow rank")
            values = analyse(ranks, events, policy in ("batch", "both"))
            values.update(elapsed=1000*samples[0]["seconds"], probe_ms=1000*samples[1]["seconds"])
            groups[n, layout, policy].append(values)
            for p, r in enumerate(ranks):
                workers[n, layout, policy, "rank", p].append(r)
                workers[n, layout, policy, "cpu", int(pins[p])].append(r)
    for k, stream in streams.items():
        require(next(stream, None) is None, ("extra", k))
    return groups, workers

def summarize(data):
    from material_reduce_verify import validate
    groups, workers = collect(data, validate(data))
    result, detail = [], []
    for n in SIZES:
        for layout in LAYOUTS:
            def times(policy):
                return [r["elapsed"] for r in groups[n, layout, policy]]

            base, compact = times("base"), times("compact")
            for policy in POLICIES:
                values = groups[n, layout, policy]
                t = times(policy)
                require(len(t) == 12, "block count")
                v = dict(n=n, layout=layout, policy=policy, median_ms=median(t),
                         p90_ms=sorted(t)[ceil(.9*len(t))-1], speedup=median(base)/median(t),
                         wins_base=sum(x<y for x, y in zip(t, base)),
                         wins_compact=sum(x<y for x, y in zip(t, compact)),
                         reductions=6 if policy in ("batch", "both") else 48)
                for i in range(3):
                    v[f"batch{i+1}_ms"] = median(t[4*i:4*i+4])
                v.update({k: median(row[k] for row in values) for k in values[0] if k != "elapsed"})
                v["probe_delta_pct"] = 100*median(r["probe_ms"]/r["elapsed"]-1 for r in values)
                result.append(v)
    for (n, layout, policy, kind, index), rows in sorted(workers.items()):
        require(len(rows) == 12, "rotation")
        detail.append(dict(n=n, layout=layout, policy=policy, kind=kind, index=index,
                           last_count=sum(r["late"] for r in rows),
                           **{k+"_ms": 1000*median(r[k] for r in rows) for k in
                              ("setup", "compute", "halo", "reduce", "lead", "after", "checkpoint")}))
    return {"summary": table(result), "workers": table(detail)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("evidence/material-reduce"))
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for name, content in summarize(args.data).items():
        path = args.data/(name+".csv")
        if args.write:
            path.write_bytes(content.encode())
        require(path.read_bytes() == content.encode(), name)
    print("288 timed, 288 diagnostic, 1152 rank records, 55296 steps, 24 groups verified")
