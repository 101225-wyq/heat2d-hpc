"""Replay whole-job isolation, pair order and previous-group controls."""
import argparse
from itertools import product
from pathlib import Path
from random import Random
from statistics import median, quantiles

from balance_report import save
from isolation_run import SCOPES, blocks, jobs, probe_jobs, schedule
from recovery_report import HEADER as RECOVERY, read_plan, trigger
from recovery_run import LIMIT
from wave_report import p90

HEADER = {
    "groups": ("scope block position first_scope prior prior_hit prior_last_ms").split()
              + RECOVERY["groups"][1:],
    "summary": ("scope mode n hits median_ms p90_ms p10_ms slow_solves first_ms "
                "detect_ms active_bind_ms active_restore_ms").split(),
    "eligibility": ("scope mode n slow_first p90_first_ms hit2 hit3 hit4 eligible "
                    "fast_next fast_both").split(),
    "blocks": ("block scope first_scope sequence first_job hits F_median_ms e_median_ms "
               "e_wins paired_saved_ms").split(),
    "pairs": ("scope block pair first F_job e_job F_ms e_ms saved_ms "
              "first_solve_saved_ms").split(),
    "order": ("scope first n e_wins median_saved_ms median_first_solve_saved_ms "
              "F_median_ms e_median_ms F_p90_ms e_p90_ms").split(),
    "sensitivity": ("scope metric F_ms e_ms saving blocks winning_blocks "
                    "loo_low loo_high positive_loo resample_low resample_high").split(),
    "contrast": ("contrast estimate_ms blocks loo_low_ms loo_high_ms positive_loo").split(),
    "transition": ("scope previous mode n median_ms first_ms prior_hits "
                   "prior_slow_last slow_first").split(),
    "state": ("scope subset last_state n slow_first median_first_ms "
              "median_total_ms blocks").split(),
    "probe": ("previous n prior_hits median_ms p90_ms first_ms prior_median_ms "
              "slow_first").split(),
    "probe_pairs": ("job pair first_prior after_F_ms after_e_ms saved_ms "
                    "first_solve_saved_ms").split(),
}


def mid(rows,key):
    return median(r[key] for r in rows) if rows else ""


def annotate(rows):
    """Match equal schedule positions, not equal MPI job numbers."""
    first = [scope for scope,_ in blocks()]
    it = iter(rows)
    for job,modes,block,scope,start in schedule():
        for position,mode in enumerate(modes,start):
            r = next(it)
            if (r["job"],r["mode"])!=(job,mode):
                raise ValueError("incorrect launch or policy")
            r.update(scope=scope,block=block,position=position,first_scope=first[block-1],
                     prior="-",prior_hit="",prior_last_ms="")
            if position>1:
                # 'previous' remains the in-process predecessor from the raw job.
                # 'prior' follows chronological order, also across fresh jobs.
                r.update(prior=prev["mode"],prior_hit=prev["hit"],
                         prior_last_ms=prev["solve6_ms"])
            prev = r


def eligibility(scope,mode,rows):
    # F only receives a label offline. Never count a virtual decision as a swap.
    hits = []
    for r in rows:
        values = [r[f"solve{i}_ms"] for i in range(1,7)]
        h = trigger("e",values,LIMIT) if mode=="F" else r["hit"]
        if h:
            hits.append((h,values[h],values[h+1]))
    return (scope,mode,len(rows),sum(x["solve1_ms"]>LIMIT for x in rows),
            p90(x["solve1_ms"] for x in rows),*(sum(h==i for h,_,_ in hits) for i in (2,3,4)),
            len(hits),sum(a<=LIMIT for _,a,_ in hits),sum(max(a,b)<=LIMIT for _,a,b in hits))


def resample(times,metric):
    # Both strategies use the same 16 sampled blocks, preserving four pairs
    # within each block and using identical draws in the two launch scopes.
    rng = Random(4950)
    ratios = []
    for _ in range(4000):
        indices = [4*rng.randrange(16) for _ in range(16)]
        f,e = (metric(t[i+j] for i in indices for j in range(4))
               for t in (times["F"],times["e"]))
        ratios.append(1-e/f)
    q = quantiles(ratios,n=40,method="inclusive")
    return q[0],q[-1]


def summarize(scope,rows,tables):
    times = {}
    for mode in "Fe":
        selected = [x for x in rows if x["mode"]==mode]
        hits = [x for x in selected if x["hit"]]
        t = [x["total_ms"] for x in selected]
        times[mode] = t
        tables["eligibility"].append(eligibility(scope,mode,selected))
        slow = sum(x[f"solve{i}_ms"]>LIMIT for x in selected for i in range(1,7))
        tables["summary"].append((scope,mode,len(t),len(hits),median(t),p90(t),
                                  quantiles(t,n=10,method="inclusive")[0],slow,
                                  mid(selected,"solve1_ms"),mid(selected,"detect_ms"),
                                  mid(hits,"bind_ms"),mid(hits,"restore_ms")))
    # Never treat the four pairs in the same block as four independent launches.
    ids = sorted({x["block"] for x in rows})
    for metric in median,p90:
        def saving(included):
            def value(mode):
                return metric(r["total_ms"] for r in rows
                              if r["mode"]==mode and r["block"] in included)
            return 1-value("e")/value("F")
        loo = [saving(set(ids)-{k}) for k in ids]
        tables["sensitivity"].append((scope,metric.__name__,metric(times["F"]),
            metric(times["e"]),saving(ids),len(ids),sum(saving({k})>0 for k in ids),
            min(loo),max(loo),sum(x>0 for x in loo),*resample(times,metric)))

    pairs = []
    for u,v in zip(rows[::2],rows[1::2],strict=True):
        a,b = (u,v) if u["mode"]=="F" else (v,u)
        f,e = a["total_ms"],b["total_ms"]
        initial = a["solve1_ms"]-b["solve1_ms"]
        pairs.append((u["mode"],f,e,initial))
        tables["pairs"].append((scope,u["block"],v["position"]//2,u["mode"],
                                a["job"],b["job"],f,e,f-e,initial))
    for k in ids:
        group = [x for x in rows if x["block"]==k]
        head = group[0]
        f,e = ([r["total_ms"] for r in group if r["mode"]==mode] for mode in "Fe")
        saved = [a-b for a,b in zip(f,e,strict=True)]
        tables["blocks"].append((k,scope,head["first_scope"],"".join(r["mode"] for r in group),
            head["job"],sum(r["hit"]>0 for r in group),median(f),median(e),
            sum(t>0 for t in saved),median(saved)))
    for first in ("all","F","e"):
        chosen = [x for x in pairs if first=="all" or x[0]==first]
        _,f,e,initial = zip(*chosen,strict=True)
        saved = [x-y for x,y in zip(f,e,strict=True)]
        tables["order"].append((scope,first,len(saved),sum(d>0 for d in saved),
                                median(saved),median(initial),median(f),median(e),p90(f),p90(e)))


def predecessor(scope,rows,tables):
    # Within each Fe/eF pair the predecessor determines the current policy.
    # At the three pair boundaries all four transitions are equally frequent.
    neighbors = [x for x in rows if x["position"]>1]
    boundary = [x for x in neighbors if x["position"] in (3,5,7)]
    for prev,mode in product("Fe",repeat=2):
        sel = [x for x in boundary if x["prior"]==prev and x["mode"]==mode]
        tables["transition"].append((scope,prev,mode,len(sel),mid(sel,"total_ms"),
            mid(sel,"solve1_ms"),sum(x["prior_hit"]>0 for x in sel),
            sum(x["prior_last_ms"]>LIMIT for x in sel),sum(x["solve1_ms"]>LIMIT for x in sel)))
    for subset,samples in (("all",neighbors),("boundary",boundary)):
        for slow in (False,True):
            sel = [x for x in samples if (x["prior_last_ms"]>LIMIT)==slow]
            tables["state"].append((scope,subset,"slow" if slow else "fast",len(sel),
                sum(x["solve1_ms"]>LIMIT for x in sel),mid(sel,"solve1_ms"),
                mid(sel,"total_ms"),len({x["block"] for x in sel})))


def forced(rows,tables):
    # A separate zero-threshold diagnostic. Only the following F is scored.
    follow = list(zip(rows[::2],rows[1::2],strict=True))
    for prev in "Fe":
        matched = [(a,b) for a,b in follow if a["mode"]==prev]
        a,b = zip(*matched,strict=True)
        if any(x["hit"]!=(2 if prev=="e" else 0) for x in a):
            raise ValueError("wrong forced trigger")
        tables["probe"].append((prev,len(b),sum(x["hit"]>0 for x in a),mid(b,"total_ms"),
            p90(x["total_ms"] for x in b),mid(b,"solve1_ms"),mid(a,"total_ms"),
            sum(x["solve1_ms"]>LIMIT for x in b)))
    for u,v in zip(follow[::2],follow[1::2],strict=True):
        a,b = (u[1],v[1]) if u[0]["mode"]=="F" else (v[1],u[1])
        f,e = a["total_ms"],b["total_ms"]
        tables["probe_pairs"].append((a["job"],v[1]["slot"]//4,u[0]["mode"],f,e,
                                      f-e,a["solve1_ms"]-b["solve1_ms"]))


def contrast(tables):
    # Compare the two scopes on the same retained block IDs. A positive
    # order gap means e did better when run second, relative to e first.
    def named(name):
        return [dict(zip(HEADER[name],r,strict=True)) for r in tables[name]]

    main = named("pairs")
    probe = named("probe_pairs")

    def record(name,ids,estimate):
        loo = [estimate(i) for i in ids]
        tables["contrast"].append((name,estimate(None),len(ids),min(loo),max(loo),
                                   sum(v>0 for v in loo)))

    def gap(scope,skip):
        def saving(mode):
            return median(r["saved_ms"] for r in main if r["scope"]==scope and
                          r["block"]!=skip and r["first"]==mode)
        return saving("F")-saving("e")

    blocks_used = sorted({r["block"] for r in main})
    for scope in SCOPES:
        record(scope+"_order_gap",blocks_used,lambda skip: gap(scope,skip))
    record("shared_minus_fresh_gap",blocks_used,
           lambda skip: gap("shared",skip)-gap("fresh",skip))
    for name,key in (("probe_total","saved_ms"),("probe_first_solve","first_solve_saved_ms")):
        record(name,sorted({r["job"] for r in probe}),
               lambda skip: median(r[key] for r in probe if r["job"]!=skip))


def report(source,output):
    main,rows,loads = read_plan(source,"main",jobs(),LIMIT)
    extra,probe,runs = read_plan(source/"probe","probe",list(probe_jobs()),0)
    if main!=extra or runs[0]["started"] < loads[-1]["started"]+loads[-1]["duration"]:
        raise ValueError("changed executable or CPU set, or overlapping campaigns")
    for data,records in ((rows,loads),(probe,runs)):
        for load in records:
            elapsed = sum(r["total_ms"] for r in data if r["job"]==load["batch"])
            if not 0<elapsed<=1000*load["duration"]:
                raise ValueError("group time exceeds launch duration")
    tables = {name:[] for name in HEADER}
    annotate(rows)
    tables["groups"] = [[r.get(k,"") for k in HEADER["groups"]] for r in rows]
    for scope in SCOPES:
        sub = [r for r in rows if r["scope"]==scope]
        summarize(scope,sub,tables)
        predecessor(scope,sub,tables)
    forced(probe,tables)
    contrast(tables)
    output.mkdir(parents=True,exist_ok=True)
    for name,header in HEADER.items():
        save(output/(name+".csv"),header,tables[name])


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    report(args.source,args.output)
