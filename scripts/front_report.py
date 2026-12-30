"""Reconstruct eight-step windows, solve sequences and same-job contrasts offline."""
import argparse
import csv
import json
from collections import defaultdict
from itertools import groupby
from math import isfinite
from pathlib import Path
from statistics import median, quantiles

from balance_report import save
from front_run import BASE, jobs
from jitter_report import check_load
from round_run import SOLVE, THREAD, MPI, SPLIT
from stability_run import FOCUS, mad
from wave_report import p90

STAGES = ("survey", "screen", "confirm", "diagnose", "paired", "cap", "capdiag", "repeat")
KEY = "stage job rep spec".split()
STATS = "n p10_ms median_ms p90_ms mad_ratio over100 max_run".split()
HEADER = {
    "summary": ["stage","panel","spec",*STATS],
    "batches": ["stage","panel","job","spec",*STATS],
    "diagnostics": KEY + (" ms primary_ms worker_ms wait_ms mpi_ms late_ms primary_rank "
                          "primary_ns_row primary_ipc primary_cycles_ns primary_involuntary "
                          "cpu_over_2pct cpu_over_max_ms changes at32 above32").split(),
    "intervals": KEY + ("rank begin end shift primary_ns_row worker_ns_row primary_ms "
                        "worker_ms mpi_ms late_ms after").split(),
    "ranks": KEY + ("rank cpu primary_ns_row primary_ms worker_ms worker_wait_ms mpi_ms "
                   "late_ms primary_ipc primary_misses_klup primary_involuntary final_shift").split(),
    "effects": ("stage metric n_batches batch_wins loo_wins loo_min_saving loo_max_saving "
                "pooled_saving").split(),
    "pairs": "stage job rep first base_ms candidate_ms saving".split(),
}


def read(rows, kind, header, *key):
    row = next(rows, [])
    if len(row)!=len(header)+1 or row[:1+len(key)]!=[kind,*map(str,key)]:
        raise ValueError(f"expected {kind} {key}")
    d = dict(zip(header, map(float,row[1:]), strict=True))
    for name,x in d.items():
        if not isfinite(x) or (x<0 and name not in ("before","after","shift")):
            raise ValueError(f"invalid {kind} {name}")
    return d


def expected(s, relax):
    # Independent two-strip model for FOCUS only (512 rows, equal split 256).
    u = s["before"]
    a,b = s["primary"]/(256-u), s["worker"]/(256+u)
    if min(a,b)<=0:
        raise ValueError("empty compute sample")
    target = (512*b-min(s["exchange"],s["primary"]/12))/(a+b)
    cap = 64 if relax and u>=32 else 32
    v = max(-64,min(cap,256-int(target+.5)))
    return u if abs(v-u)<8 else v


def diagnose(rows, key, wall, cpus, tables):
    stage,job,rep,spec = key
    cuts = [*map(int,spec.split("+")[0].split(",")),96]
    ranks = range(4)
    windows, threads, calls = [], [], []
    for r in ranks:
        w = [read(rows,"interval","rep rank end pmpi late".split(),rep,r,end) for end in cuts]
        m = read(rows,"mpi",MPI,rep,r)
        if (m["calls"]!=192 or not 0<m["longest"]<=m["pmpi"] or
                m["peak_gap"]>min(m["longest"],m["late"])+1e-8 or
                any(v["late"]>v["pmpi"]+1e-8 for v in w) or
                any(abs(sum(v[k] for v in w)-m[k])>1e-8 for k in ("pmpi","late"))):
            raise ValueError("inconsistent MPI intervals")
        windows.append(w)
        calls.append(m)
        for tid in range(2):
            t = read(rows,"thread",THREAD,rep,r,tid)
            if (t["cpu"]!=cpus[2*r+tid] or t["blocks"]!=12 or
                    t["enabled"]!=t["running"] or min(t[k] for k in
                    ("running","cycles","instructions","compute","run","elapsed"))<=0 or
                    t["elapsed"]>t["window"]+1e-6 or
                    t["compute"]+t["wait"]+t["exchange"]>t["elapsed"]+1e-6 or
                    t["bulk"]+t["edge"]>t["wait"]+1e-6 or
                    (t["exchange"] if tid else m["pmpi"]>t["exchange"]+1e-6) or
                    any(not t[k].is_integer() for k in ("cycles","instructions","refs","misses",
                                                        "enabled","major","minor","voluntary","involuntary"))):
                raise ValueError("inconsistent thread measurement")
            threads.append(t)
    if max(t["elapsed"] for t in threads)!=wall:
        raise ValueError("invalid solve maximum")

    shifts, owned = [0]*4, [0]*4
    remaining = [[a["compute"],b["compute"],a["exchange"]]
                 for a,b in zip(threads[::2],threads[1::2],strict=True)]
    start = changes = 0
    for i,end in enumerate(cuts):
        for r in ranks:
            u = shifts[r]
            a,b = threads[2*r:2*r+2]
            if end<96:
                s = read(rows,"split",SPLIT,rep,r)
                v = expected(s,spec.endswith("+cap")) if s["before"]==u else None
                if s["after"]!=v or s["blocks"]!=(end-start)//8:
                    raise ValueError("invalid feedback")
                p,q,e = s["primary"],s["worker"],s["exchange"]
                remaining[r] = [x-y for x,y in zip(remaining[r],(p,q,e),strict=True)]
                if end==cuts[-2] and any((t["primary"],t["worker"],t["probe_mpi"])!=(p,q,e)
                                         for t in (a,b)):
                    raise ValueError("invalid final sample")
                changes += u!=v
            else:
                p,q,e = remaining[r]
                v = u
            w = windows[r][i]
            if min(p,q)<=0 or w["pmpi"]>e+1e-6:
                raise ValueError("inconsistent interval times")
            n = end-start
            owned[r] += n*(256-u)
            shifts[r] = v
            tables["intervals"].append((*key,r,start,end,u,1e9*p/(n*(256-u)),1e9*q/(n*(256+u)),
                                        1e3*p,1e3*q,1e3*w["pmpi"],1e3*w["late"],v))
        start = end
    for r in ranks:
        a,b = threads[2*r:2*r+2]
        if (a["rows"]!=owned[r] or b["rows"]!=512*96-owned[r] or a["elapsed"]!=b["elapsed"] or
                a["shift"]!=shifts[r] or b["shift"]!=shifts[r]):
            raise ValueError("thread ownership mismatch")
        tables["ranks"].append((*key,r,int(a["cpu"]),1e9*a["compute"]/owned[r],
            a["compute"]*1000,b["compute"]*1000,b["wait"]*1000,calls[r]["pmpi"]*1000,
            calls[r]["late"]*1000,a["instructions"]/a["cycles"],
            1000*a["misses"]/(owned[r]*FOCUS[0]),int(a["involuntary"]),shifts[r]))
    t = max(threads[::2],key=lambda x:x["compute"])
    tables["diagnostics"].append((*key,1000*wall,1000*t["compute"],
        1000*max(x["compute"] for x in threads[1::2]),1000*max(x["wait"] for x in threads),
        1000*max(x["pmpi"] for x in calls),1000*max(x["late"] for x in calls),
        int(t["rank"]),1e9*t["compute"]/t["rows"],t["instructions"]/t["cycles"],
        t["cycles"]/t["running"],t["involuntary"],
        sum(t["run"]>t["window"]*1.02 for t in threads),
        1000*max(0,max(x["run"]-x["window"] for x in threads)),
        changes,shifts.count(32),sum(u>32 for u in shifts)))
    return threads


def stats(runs):
    # Never count across independent MPI jobs. In crossover jobs this is
    # consecutive repetitions of one option, separated by the other option.
    times = [x for run in runs for x in run]
    streak = max((len(list(g)) for run in runs for k,g in groupby(run,lambda t:t>100) if k), default=0)
    return (len(times),quantiles(times,n=10,method="inclusive")[0],median(times),p90(times),
            mad(times),sum(t>100 for t in times),streak)


def report(source, output):
    tables = {name:[] for name in HEADER}
    groups = defaultdict(list)
    choice = json.loads((source/"confirm/jobs.json").read_text())[1][2]
    identities = {}
    for stage in STAGES:
        folder = source/stage
        info = (folder/"environment.txt").read_text().splitlines()
        if len(info)<9 or not info[7]:
            raise ValueError("missing build identity")
        family = ("rounds" if stage in ("survey","screen","confirm","diagnose") else
                  "relief" if stage in ("cap","repeat") else stage)
        if identities.setdefault(family,info[7])!=info[7]:
            raise ValueError("binary changed within comparison")
        plan = list(jobs(stage,choice))
        if json.loads((folder/"jobs.json").read_text())!=[list(row) for row in plan]:
            raise ValueError("invalid campaign plan")
        raw = folder/"raw"
        if {p.stem for p in raw.glob("*.csv")}!={x[0] for x in plan}|{"load"}:
            raise ValueError("missing or extra raw data")
        loads = check_load(raw,"front",[(phase,job[-1] if phase=="paired" else job,*FOCUS)
                                        for job,phase,_,_ in plan])
        for (job,phase,spec,repeats),load in zip(plan,loads,strict=True):
            cpus = list(map(int,load["cpus"].split("|")))
            panel = job[1] if stage=="screen" else "-"
            if stage in ("cap","repeat") or (stage=="capdiag" and job.endswith("B")):
                spec += "+cap"
            runs = {BASE:[],spec:[]} if phase=="paired" else {spec:[]}
            with (raw/(job+".csv")).open(newline="") as f:
                rows = csv.reader(f)
                for rep in range(1,repeats+1):
                    order = list(runs)
                    if phase=="paired" and (rep+int(job.endswith("B")))%2:
                        order.reverse()
                    for pos,label in enumerate(order,1):
                        if phase=="paired":
                            name = "base" if label==BASE else "chosen"
                            line = next(rows,[])
                            if line[:4]!=["time",str(rep),str(pos),name] or len(line)!=7:
                                raise ValueError("invalid crossover order")
                            seconds,d1,d2 = map(float,line[4:])
                        else:
                            r = read(rows,"solve",SOLVE,rep)
                            seconds,d1,d2 = r["seconds"],r["current_diff"],r["previous_diff"]
                        if not isfinite(seconds) or seconds<=0 or not d1==d2==0:
                            raise ValueError("bad solve time or nonzero field error")
                        runs[label].append(seconds*1000)
                        if phase=="diag":
                            diagnose(rows,(stage,job,rep,label),seconds,cpus,tables)
                    if phase=="paired":
                        old,new = runs[BASE][-1],runs[spec][-1]
                        tables["pairs"].append((stage,job,rep,order[0],old,new,1-new/old))
                if next(rows,None) is not None:
                    raise ValueError("extra records")
            for label,run in runs.items():
                groups[stage,panel,label].append(run)
                tables["batches"].append((stage,panel,job,label,*stats([run])))
    for key,runs in groups.items():
        tables["summary"].append((*key,*stats(runs)))
    for row in tables["summary"]:
        print(*row[:4],f"median={row[5]:.3f} p90={row[6]:.3f} >100={row[8]} streak={row[9]}")
    for stage in ("confirm","paired","cap","repeat"):
        runs_a,runs_b = (v for k,v in groups.items() if k[0]==stage)
        for metric in (median,p90):
            wins = sum(metric(y)<metric(x) for x,y in zip(runs_a,runs_b,strict=True))
            def without(runs, omit):
                return metric([t for i,run in enumerate(runs) if i!=omit for t in run])
            loo = [1-without(runs_b,i)/without(runs_a,i) for i in range(len(runs_a))]
            tables["effects"].append((stage,metric.__name__,len(loo),wins,sum(x>0 for x in loo),
                                      min(loo),max(loo),1-without(runs_b,None)/without(runs_a,None)))
            print(stage,metric.__name__,f"batch wins={wins}/{len(loo)}",
                  f"leave-one-out wins={sum(x>0 for x in loo)} range={min(loo):+.2%}..{max(loo):+.2%}")

    output.mkdir(parents=True,exist_ok=True)
    for name,header in HEADER.items():
        save(output/(name+".csv"),header,tables[name])


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    report(args.source,args.output)
