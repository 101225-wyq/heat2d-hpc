"""Audit fixed-placement warmups and measure their cost on the same rank clock."""
import argparse
from collections import defaultdict
from math import isfinite
from pathlib import Path
import re
from statistics import median

from balance_report import save
from recovery_report import parse, read_plan
from recovery_run import LIMIT
from warmup_run import SCOPES, blocks, jobs, schedule
from wave_report import p90

HEADER = {
    "targets": ("block first_scope scope job position slot mode prior_last_ms warm_last_ms "
                "warm_ms target_ms compute_ms span_ms job_ms first_ms "
                "solve2_ms solve3_ms solve4_ms solve5_ms solve6_ms").split(),
    "summary": ("scope mode n target_ms target_p90_ms first_ms slow_first compute_ms "
                "compute_p90_ms span_ms span_p90_ms warm_ms job_ms").split(),
    "pairs": ("scope block pair first direct_job warm_job target_saved_ms first_saved_ms "
              "compute_saved_ms span_saved_ms").split(),
    "order": ("scope first pairs target_wins target_delta_ms first_delta_ms "
              "compute_wins compute_delta_ms span_wins span_delta_ms").split(),
    "effects": ("scope metric statistic direct_ms warm_ms saving winning_blocks "
                "loo_low loo_high positive_loo").split(),
    "state": ("mode prior_last n slow_first median_first_ms median_target_ms").split(),
    "launch": ("mode metric fresh_ms shared_ms fresh_minus_shared_ms "
               "matched_delta_ms shared_wins n").split(),
}


def parse_groups(text,order,limit,cpus):
    """Check role, CPU, both layers and each rank's own warmup + target span."""
    if not re.fullmatch(r"P?(?:D|WT)+",order) or len(order)>32:
        raise ValueError("expected optional P followed by D or WT groups")
    lines = text.splitlines()
    if len(lines)!=13*len(order):
        raise ValueError("incorrect group count")
    data = "\n".join(row for i,row in enumerate(lines) if i%13)
    rows = parse(data,"F"*len(order),limit,cpus)
    previous = None
    for i,(role,row) in enumerate(zip(order,rows,strict=True)):
        chunk = lines[13*i:13*i+13]
        fields = chunk[0].split(",")
        if len(fields)!=7 or fields[:3]!=["span",str(i+1),role]:
            raise ValueError("inconsistent role or missing rank span")
        span = list(map(float,fields[3:]))
        totals = [float(x.split(",")[3]) for x in chunk[3:7]]
        if not all(isfinite(x) and x>0 for x in span):
            raise ValueError("invalid time span")
        if role=="T":
            work = [a+b for a,b in zip(previous,totals,strict=True)]
            if any(w>=t for w,t in zip(work,span,strict=True)):
                raise ValueError("interval excludes warmup or reset")
        else:
            if span!=totals:
                raise ValueError("unexpected cost for a single group")
            work = totals
        row.update(role=role,compute_ms=max(work)*1000,span_ms=max(span)*1000)
        previous = totals
    return rows


def targets(source):
    _,data,loads = read_plan(source,"warmup",jobs(),LIMIT,parser=parse_groups)
    first = [scope for scope,_ in blocks()]
    by_job = defaultdict(list)
    for row in data:
        by_job[row["job"]].append(row)
    out = []
    for (j,_,block,scope,pos),load in zip(schedule(),loads,strict=True):
        group = by_job[j]
        duration = 1000*load["duration"]
        if sum(x["span_ms"] for x in group if x["role"]!="W")>duration:
            raise ValueError("intervals exceed job duration")
        prior = warm = None
        for r in group:
            role = r["role"]
            if role=="P":
                # Exclude the common primer from the preceding-target analysis.
                continue
            if role=="W":
                warm = r
                continue
            out.append(dict(r,scope=scope,block=block,first_scope=first[block-1],
                position=pos,mode="W" if warm else "D",target_ms=r["total_ms"],
                first_ms=r["solve1_ms"],warm_ms=warm["total_ms"] if warm else 0,
                warm_last_ms=warm["solve6_ms"] if warm else "",
                prior_last_ms=prior["solve6_ms"] if prior else "",job_ms=duration))
            prior,warm = r,None
            pos += 1
    return out


def med(rows,name):
    return median(r[name] for r in rows) if rows else ""


def paired(scope,rows,tables):
    samples = []
    for u,v in zip(rows[::2],rows[1::2],strict=True):
        d,w = (u,v) if u["mode"]=="D" else (v,u)
        if d["block"]!=w["block"] or d["mode"]!="D" or w["mode"]!="W":
            raise ValueError("invalid within-block pair")
        delta = [d[k]-w[k] for k in ("target_ms","first_ms","compute_ms","span_ms")]
        tables["pairs"].append((scope,u["block"],v["position"]//2,u["mode"],d["job"],w["job"],*delta))
        samples.append((u["mode"],delta))
    for first in ("all","D","W"):
        sel = [v for m,v in samples if first=="all" or first==m]
        target,initial,compute,span = zip(*sel,strict=True)
        tables["order"].append((scope,first,len(sel),sum(x>0 for x in target),median(target),
            median(initial),sum(x>0 for x in compute),median(compute),
            sum(x>0 for x in span),median(span)))


def effects(scope,rows,tables):
    ids = {x["block"] for x in rows}
    for key in ("first_ms","target_ms","compute_ms","span_ms"):
        for metric in (median,p90):
            def stats(selected):
                return [metric(x[key] for x in rows if x["block"] in selected and x["mode"]==m)
                        for m in "DW"]
            def saving(selected):
                d,w = stats(selected)
                return 1-w/d
            loo = [saving(ids-{i}) for i in ids]
            tables["effects"].append((scope,key,metric.__name__,*stats(ids),saving(ids),
                sum(saving({i})>0 for i in ids),min(loo),max(loo),sum(x>0 for x in loo)))


def report(source,output):
    rows = targets(source)
    tables = {k:[] for k in HEADER}
    tables["targets"] = [[r[k] for k in HEADER["targets"]] for r in rows]
    for scope in SCOPES:
        samples = [r for r in rows if r["scope"]==scope]
        for mode in "DW":
            sel = [r for r in samples if r["mode"]==mode]
            def high(k):
                return p90(r[k] for r in sel)
            tables["summary"].append((scope,mode,len(sel),med(sel,"target_ms"),high("target_ms"),
                med(sel,"first_ms"),sum(x["first_ms"]>LIMIT for x in sel),
                med(sel,"compute_ms"),high("compute_ms"),med(sel,"span_ms"),high("span_ms"),
                med(sel,"warm_ms"),med(sel,"job_ms") if scope=="fresh" else ""))
        paired(scope,samples,tables)
        effects(scope,samples,tables)
    for mode in "DW":
        # The preceding *measured* target is before any optional W.
        for slow in (False,True):
            sel = [r for r in rows if r["mode"]==mode and r["prior_last_ms"]!=""
                   and (r["prior_last_ms"]>LIMIT)==slow]
            tables["state"].append((mode,"slow" if slow else "fast",len(sel),
                sum(x["first_ms"]>LIMIT for x in sel),med(sel,"first_ms"),med(sel,"target_ms")))
        f,s = ([r for r in rows if r["scope"]==scope and r["mode"]==mode] for scope in SCOPES)
        for k in ("first_ms","target_ms","span_ms"):
            diff = [a[k]-b[k] for a,b in zip(f,s,strict=True)]
            tables["launch"].append((mode,k,med(f,k),med(s,k),med(f,k)-med(s,k),
                                     median(diff),sum(x>0 for x in diff),len(diff)))
    output.mkdir(parents=True,exist_ok=True)
    for name,header in HEADER.items():
        save(output/(name+".csv"),header,tables[name])


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    report(args.source,args.output)
