"""Audit a four-way campaign and separate time, process accounting and profile results."""
import argparse
import csv
from pathlib import Path
from statistics import median, quantiles

from adaptive_report import read, transfer
from balance_report import save
from budget_report import budget, direct_combined
from jitter_report import check_load
from selection_report import read_campaign
from selection_run import KEY, TRACE
from stability_run import best, mad
from wave_run import batches, MODES, JOBS, HOLDOUT, METRICS

COMMON = KEY[1:]
HEADERS = {
    "summary": COMMON + ("mode n median_ms p90_ms mad_ratio median_shift_span zero cap "
                          "median_cpu_fraction voluntary involuntary minor major "
                          "rho_involuntary rho_probe_mpi rho_shift_span").split(),
    "effects": COMMON + ("control candidate wins lower_batches paired_saving pooled_saving "
                          "p90_saving worst_batch best_batch").split(),
    "batch": COMMON + ["batch"] + [m+"_ms" for m in MODES] +
             [m+"_saving" for m in MODES[1:]],
    "profile": COMMON + ("mode n exchange_ms primary_ms finish_ms worker_ms worker_finish_ms").split(),
}
PAIRS = (("lite","damped"), ("lite","wave"), ("lite","blend"),
         ("damped","blend"), ("wave","blend"))


def verify(traces, trial, seconds, metrics, *, fields=METRICS, extra=None):
    phase, _, _, ny, steps, ranks, team, _, _, mode = trial
    key = trial[1:7]
    if not direct_combined(key) or steps < 64 or budget(key)[0] <= 4*2**20:
        raise ValueError("expected large local-probe regime")
    shifts, calls, samples = [], [], []
    zeros = caps = 0
    for rank in range(ranks):
        n = ny//ranks + (rank < ny%ranks)
        q = (n+team-1)//team
        record = read(traces, (*trial, 1, rank, steps, 4, 2), len(TRACE))
        shift, mpi, primary, worker = record[:4]
        target = min(q//8, transfer(n,team,mpi,primary,worker))
        if mode in ("damped","blend","early","tile4","tile8","front4","front8"):
            target = (target+q//16+1)//2
        if shift != target or min(record[1:4]) <= 0 or any(record[4:]):
            raise ValueError("unexpected four-step decision or selection collective")
        shifts.append(shift)
        calls.append(mpi)
        zeros += shift == 0
        caps += shift == q//8
        row = read(metrics, (*trial, rank), len(fields))
        wall, cpu = row[:2]
        if not 0 < wall <= seconds or cpu <= 0 or any(not x.is_integer() for x in row[2:6]):
            raise ValueError("invalid process counters")
        if phase == "time":
            if any(row[6:]):
                raise ValueError("instrumented timing round")
        elif (row[11] != n*steps or min(row[6:11]) <= 0 or sum(row[6:9]) > wall+1e-6
              or max(row[9:11]) > wall+1e-6):
            raise ValueError("bad profile or row total")
        samples.append(row)
    if max(r[0] for r in samples) != seconds:
        raise ValueError("MPI maximum inconsistent with rank times")
    totals = [sum(c) for c in zip(*samples, strict=True)]
    # Counts are per solve. Profile times are means across ranks for this solve.
    result = (max(shifts)-min(shifts), zeros, caps, totals[1]/(team*totals[0]),
            *totals[2:6], max(calls), *(1e3*v/ranks for v in totals[6:11]))
    return result if extra is None else result + extra(trial, samples)


def read_block(folder, jobs):
    with (folder/"metrics.csv").open(newline="") as stream:
        metrics = csv.reader(stream)
        if next(metrics, []) != METRICS:
            raise ValueError("unexpected metrics header")
        def check(trace, trial, seconds):
            return verify(trace, trial, seconds, metrics)
        result = read_campaign(folder, lambda: jobs, MODES, check, trace_first=True)
        if next(metrics, None) is not None:
            raise ValueError("extra metric record")
        return result


def ranks(values):
    # Midranks for ties. The shift by one cancels when centering.
    ordered = sorted(values)
    return [ordered.index(v) + (ordered.count(v)-1)/2 for v in values]


def rho(x, y):
    """Spearman association, descriptive only. A constant series has no rank correlation."""
    mean = (len(x)-1)/2
    a = [v-mean for v in ranks(x)]
    b = [v-mean for v in ranks(y)]
    norm = (sum(v*v for v in a)*sum(v*v for v in b))**.5
    return sum(i*j for i,j in zip(a,b,strict=True))/norm if norm else ""


def p90(values):
    return quantiles(values, n=10, method="inclusive")[-1]


def savings(old, new):
    return median(1-b/a for a,b in zip(old,new,strict=True))


def summarize(root, confirm=False):
    screen, paired = root/"screen", root/("confirm" if confirm else "paired")
    if (paired/"topology.json").read_bytes() != (screen/"topology.json").read_bytes():
        raise ValueError("CPU topology changed")
    layout = best(screen)
    blocks, loads = [], []
    for name, jobs in batches(confirm):
        folder = paired/name
        loads.extend(check_load(folder, layout, jobs))
        blocks.append((name, *read_block(folder, jobs)))
    if any(a["started"]+a["duration"] > b["started"] for a,b in zip(loads,loads[1:])):
        raise ValueError("overlapping launches")
    tables = {k: [] for k in HEADERS}
    for job in (HOLDOUT if confirm else JOBS):
        all_times = {m: [] for m in MODES}
        counts = {m: [] for m in MODES}
        diagnostic = {m: [] for m in MODES}
        contrasts = {pair: [] for pair in PAIRS}
        for name, runs, info in blocks:
            key = (name[-1], *job)
            if not runs:
                for m in MODES:
                    diagnostic[m].extend(info[key, "diagnose", m])
                continue
            t = runs[key]
            for m in MODES:
                all_times[m].extend(t[m])
                counts[m].extend(info[key, "time", m])
            for a,b in PAIRS:
                contrasts[a,b].append(1-median(t[b])/median(t[a]))
            tables["batch"].append((*job, name, *(1000*median(t[m]) for m in MODES),
                                    *(savings(t["lite"],t[m]) for m in MODES[1:])))
        for m, seconds in all_times.items():
            v = list(zip(*counts[m],strict=True))
            tables["summary"].append((*job,m,len(seconds),1000*median(seconds),1000*p90(seconds),
                                      mad(seconds),median(v[0]),sum(v[1]),sum(v[2]),median(v[3]),
                                      *(sum(k) for k in v[4:8]),rho(seconds,v[5]),
                                      rho(seconds,v[8]),rho(seconds,v[0])))
            if confirm:
                continue
            d = list(zip(*diagnostic[m],strict=True))
            tables["profile"].append((*job,m,len(diagnostic[m]),*(median(k) for k in d[9:])))
        for (a,b), differences in contrasts.items():
            old, new = all_times[a], all_times[b]
            wins = sum(y < x for x,y in zip(old,new,strict=True))
            tables["effects"].append((*job,a,b,wins,sum(x>0 for x in differences),
                                      savings(old,new),1-median(new)/median(old),1-p90(new)/p90(old),
                                      min(differences),max(differences)))
    if confirm:
        del tables["profile"]
    return tables, loads


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    result, load = summarize(args.root, args.confirm)
    n = 4 if args.confirm else 6
    prefix = "confirm-" if args.confirm else ""
    args.output.mkdir(parents=True,exist_ok=True)
    for name, table in result.items():
        save(args.output/(prefix+name+".csv"),HEADERS[name],table)
        print(name, len(table))
    for r in result["effects"]:
        if r[5] == "lite":
            print(*r[:7], f"wins={r[7]}/{8*n} lower_batches={r[8]}/{n} paired={r[9]:+.2%} "
                  f"pooled={r[10]:+.2%} p90={r[11]:+.2%}")
    print("max pre_busy, other_busy, cpu_stall", *(max(r[k] for r in load)
          for k in ("pre_busy","other_busy","cpu_stall")), "swap",sum(r["swap_pages"] for r in load))
