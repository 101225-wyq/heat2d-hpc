"""Replay online trigger decisions and compare complete six-solve groups."""
import argparse
from collections import defaultdict
import csv
import json
from math import isfinite
from pathlib import Path
from statistics import median, quantiles

from balance_report import save
from jitter_report import check_load
from position_run import mapping
from recovery_run import STAGES, LIMIT, jobs
from stability_run import FOCUS
from wave_report import p90

HEADER = {
    "groups": ("stage job slot previous mode hit total_ms detect_ms bind_ms restore_ms "
               "post2_ms trigger_ms next_ms second_ms fast_next fast_both "
               "solve1_ms solve2_ms solve3_ms solve4_ms solve5_ms solve6_ms").split(),
    "summary": ("stage mode n triggered fast_next fast_both median_ms p90_ms p10_ms "
                "post2_ms bind_ms restore_ms detect_ms trigger_ms next_ms").split(),
    "effects": ("stage base mode metric saving jobs job_wins loo_min loo_max loo_wins").split(),
    "order": "first n candidate_wins median_saved_ms median_first_solve_saved_ms".split(),
    "pairs": "job pair first baseline_ms candidate_ms saving".split(),
    "natural": ("stage mode rule n eligible fast_next fast_both trigger_ms "
                "next_ms second_ms").split(),
    "windows": "stage mode hit n fast_next fast_both trigger_ms post2_ms".split(),
}


def trigger(mode, times, limit):
    """One-based hit. The last two solves are reserved for follow-up."""
    if mode=="F":
        return 0
    for i,x in enumerate(times[:4]):
        if x>limit and (mode.isupper() or (i>0 and times[i-1]>limit)):
            return i+1
    return 0


def parse(text,order,limit,cpus):
    if len(cpus)!=8 or len(set(cpus))!=8 or any(m not in "FMSBEbe" for m in order):
        raise ValueError("invalid CPU set or policy")
    rows = csv.reader(text.splitlines())
    result = []
    for g,m in enumerate(order,1):
        group = next(rows,[])
        maps = next(rows,[])
        times = []
        for r in range(4):
            row = next(rows,[])
            if len(row)!=14 or row[:3]!=["rank",str(g),str(r)]:
                raise ValueError("missing rank record")
            values = list(map(float,row[3:]))
            if not all(isfinite(x) and x>=0 for x in values) or min(values[5:])<=0:
                raise ValueError("invalid clock")
            times.append(values)
        # Verify the decision at full precision, using the exact seconds
        # threshold of the driver. Each phase has its own critical rank.
        total,detect,bind,restore,post,*solves = map(max,zip(*times,strict=True))
        hit = trigger(m,solves,limit/1000)
        if group!=["group",str(g),m,str(limit),str(hit)]:
            raise ValueError("inconsistent threshold or trigger")
        act = hit>0 and m not in "FM"
        target = m.upper() if act and m!="S" else "A"
        expected = [*cpus,*mapping(cpus,target),*cpus]
        if maps!=["map",str(g),*map(str,expected)]:
            raise ValueError("initial, active or restored CPU map mismatch")
        for t,d,b,z,p,*steps in times:
            if ((d>0)!=(m!="F") or (b>0)!=act or (z>0)!=act or (p>0)!=bool(hit)
                    or t+1e-8 < sum(steps)+d+b+z or p>t
                    or (hit and p+1e-8 < sum(steps[hit:hit+2])+b)):
                raise ValueError("inconsistent timing scope")
        for j in range(1,7):
            check = next(rows,[])
            if (len(check)!=5 or check[:3]!=["check",str(g),str(j)] or
                    not float(check[3])==float(check[4])==0):
                raise ValueError("missing or inaccurate time layer")
        data = dict(slot=g,previous=order[g-2] if g>1 else "-",mode=m,hit=hit,
                    total_ms=total*1000, detect_ms=detect*1000,bind_ms=bind*1000,
                    restore_ms=restore*1000,post2_ms=post*1000 if hit else "")
        if hit:
            a,b,c = solves[hit-1:hit+2]
            data.update(trigger_ms=1000*a,next_ms=1000*b,second_ms=1000*c,
                        fast_next=int(b<=limit/1000),fast_both=int(max(b,c)<=limit/1000))
        data.update({f"solve{i}_ms":1000*x for i,x in enumerate(solves,1)})
        result.append(data)
    if next(rows,None) is not None:
        raise ValueError("extra rows")
    return result


def collect(root,stage,choice):
    key,data,_ = read_plan(root,stage,list(jobs(stage,choice)),LIMIT)
    return key,data


def read_plan(root,stage,plan,limit,*,parser=parse):
    if json.loads((root/"jobs.json").read_text())!=[list(j) for j in plan]:
        raise ValueError("invalid job plan")
    raw = root/"raw"
    if {p.stem for p in raw.glob("*.csv")}!={j[0] for j in plan}|{"load"}:
        raise ValueError("missing or extra jobs")
    env = (root/"environment.txt").read_text().splitlines()
    if len(env)<9 or env[6]!="adaptive-block8 steps=8,24 cap=normal" or not env[7]:
        raise ValueError("unidentified kernel")
    loads = check_load(raw,"front",[(stage,job,*FOCUS) for job,_ in plan])
    data = []
    for (job,order),load in zip(plan,loads,strict=True):
        cpus = list(map(int,load["cpus"].split("|")))
        samples = parser((raw/(job+".csv")).read_text(),order,limit,cpus)
        for sample in samples:
            sample.update(stage=stage,job=job)
            data.append(sample)
    return (env[7],loads[0]["cpus"]),data,loads


def choose(data,base):
    def stats(m):
        t = [x["total_ms"] for x in data if x["mode"]==m]
        return median(t),p90(t)
    ref = stats(base)
    def score(m):
        return max(t/r for t,r in zip(stats(m),ref,strict=True))
    return min(sorted({x["mode"] for x in data if x["mode"] in "BEbe"}),key=score)


def mid(data,key):
    return median(x[key] for x in data) if data else ""


def recover(hits):
    return sum(x["fast_next"] for x in hits),sum(x["fast_both"] for x in hits)


def natural(stage,mode,rows,tables):
    # Offline labels for F do not introduce a collective or change its time.
    # Never infer what a different rule would have done after an intervention.
    rules = (1,2) if mode=="F" else (2 if mode.islower() else 1,)
    for rule in rules:
        selected = []
        for x in rows:
            times = [x[f"solve{i}_ms"] for i in range(1,7)]
            h = trigger("B" if rule==1 else "b",times,LIMIT) if mode=="F" else x["hit"]
            if h:
                selected.append(times[h-1:h+2])
        count = len(selected)
        med = [median(t[i] for t in selected) if count else "" for i in range(3)]
        tables["natural"].append((stage,mode,rule,len(rows),count,
            sum(t[1]<=LIMIT for t in selected),sum(max(t[1:])<=LIMIT for t in selected),*med))


def summarize(stage,data,tables):
    base = "M" if stage=="screen" else "F"
    by_mode = defaultdict(list)
    for x in data:
        by_mode[x["mode"]].append(x)
        tables["groups"].append([x.get(k,"") for k in HEADER["groups"]])
    ids = sorted({x["job"] for x in data},key=int)
    for mode,rows in by_mode.items():
        natural(stage,mode,rows,tables)
        hits = [x for x in rows if x["hit"]]
        t = [x["total_ms"] for x in rows]
        tables["summary"].append((stage,mode,len(rows),len(hits),*recover(hits),median(t),p90(t),
            quantiles(t,n=10,method="inclusive")[0],mid(hits,"post2_ms"),mid(hits,"bind_ms"),
            mid(hits,"restore_ms"),mid(rows,"detect_ms"),mid(hits,"trigger_ms"),mid(hits,"next_ms")))
        for i in range(1,5):
            sub = [x for x in hits if x["hit"]==i]
            tables["windows"].append((stage,mode,i,len(sub),*recover(sub),
                                      mid(sub,"trigger_ms"),mid(sub,"post2_ms")))
        if mode==base:
            continue
        for metric in (median,p90):
            def saving(selected):
                def value(code):
                    return metric(x["total_ms"] for x in by_mode[code] if x["job"] in selected)
                return 1-value(mode)/value(base)
            loo = [saving(set(ids)-{j}) for j in ids]
            tables["effects"].append((stage,base,mode,metric.__name__,saving(ids),len(ids),
                sum(saving({j})>0 for j in ids),min(loo),max(loo),sum(x>0 for x in loo)))
    if stage=="repeat":
        by_first = defaultdict(list)
        for i in range(0,len(data),2):
            u,v = data[i:i+2]
            a,b = (u,v) if u["mode"]=="F" else (v,u)
            x,y = a["total_ms"],b["total_ms"]
            tables["pairs"].append((a["job"],i%8//2+1,u["mode"],x,y,1-y/x))
            # The first solve ends before any online decision in the group.
            delta = (x-y,a["solve1_ms"]-b["solve1_ms"])
            by_first["all"].append(delta)
            by_first[u["mode"]].append(delta)
        for first,values in sorted(by_first.items()):
            saved,initial = zip(*values,strict=True)
            tables["order"].append((first,len(saved),sum(t>0 for t in saved),
                                    median(saved),median(initial)))


def report(source,output,until="repeat"):
    tables = {name:[] for name in HEADER}
    identity = choice = None
    for stage in STAGES:
        key,rows = collect(source/stage,stage,choice)
        if identity and identity!=key:
            raise ValueError("binary or CPU set changed")
        identity = key
        summarize(stage,rows,tables)
        if stage!="repeat":
            choice = choose(rows,"M" if stage=="screen" else "F")
        if stage==until:
            break
    if output is not None:
        output.mkdir(parents=True,exist_ok=True)
        for name,header in HEADER.items():
            save(output/(name+".csv"),header,tables[name])
    return choice


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path,nargs="?")
    p.add_argument("--select-after",choices=("screen","confirm"))
    args = p.parse_args()
    if args.select_after:
        print(report(args.source,args.output,args.select_after))
    elif args.output:
        report(args.source,args.output)
    else:
        p.error("supply an output directory or --select-after")
