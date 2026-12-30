"""Audit the pre-solve phase before comparing end-to-end MPI queue times."""
import argparse
import csv
import json
from pathlib import Path
from statistics import mean, median

from balance_report import save
from batch_report import LIFETIME, PHASES, expect, p90, read_job
from batch_run import CASES, RANKS, TEAM
from init_run import MODES, schedule

PARTS = "alloc_ms generate_ms scatter_ms wait_ms".split()
TIMES = ["prepare_ms", *PARTS, "solve_ms", "gather_ms", "check_ms", "lifetime_ms"]
KEY = ["block","slot","mode"]
HEADER = {
    "summary": ["mode","blocks","median_ms","p90_ms","cases_per_s","mean_ms",*TIMES],
    "queues": KEY+["total_ms",*TIMES],
    "cases": KEY+["case", *PARTS, "solve_ms","gather_ms","check_ms"],
    "effects": ("baseline candidate first n wins median_saved_ms median_speedup "
                "mean_saved_ms mean_prepare_saved_ms loo_min_ms loo_max_ms").split(),
}


def check_group(rows, key):
    group = expect(rows, "group", 9)
    mean_load,peak,other = map(float, group[5:8])
    if (group[1:4]!=list(map(str,key)) or not 1<=int(group[4])<=60 or
            not 0<=mean_load<=.05 or not mean_load<=peak<=.25 or
            not 0<=other<=1 or int(group[8])!=0):
        raise ValueError("incorrect order, start load or swap")


def unpack(rows, key, cpus):
    block,slot,mode = key
    check_group(rows,key)
    launch = expect(rows, "launch", 3)
    if expect(rows, "mode", 2)[1]!=mode:
        raise ValueError("initializer mismatch")
    job = expect(rows, "job", 10+len(cpus))
    records = [launch,job]
    prep = []
    previous = int(job[8])
    for i in range(1, CASES+1):
        initial = expect(rows, "prepare", 5)
        case = expect(rows, "case", 8)
        a,g,s = map(int,initial[2:])
        ready = int(case[2])
        if (int(initial[1])!=i or not previous<a<g<=s<ready or (s>g)!=(mode=="scatter")):
            raise ValueError("inconsistent initialization times or case")
        prep.append([a-previous,g-a,s-g,ready-s])
        previous = int(case[5])
        records.append(case)
    # Reuse the unchanged batch audit of both fields, CPU IDs, all clocks
    # and queue duration. Accumulate overlapping subphases only once.
    start,end,ns,cases = read_job(iter(records),cpus,(block,slot,CASES),1)
    if sum(map(sum,prep))!=ns[3]:
        raise ValueError("initialization duration mismatch")
    phases = dict(zip(PHASES,ns,strict=True))
    phases["lifetime_ms"] = sum(phases[k] for k in LIFETIME)
    phases.update(zip(PARTS,map(sum,zip(*prep,strict=True)),strict=True))
    queue = dict(zip(KEY,key,strict=True), total_ms=(end-start)/1e6)
    queue.update((k,phases[k]/1e6) for k in TIMES)
    details = [[*key, c[3], *(t/1e6 for t in intervals), *c[-3:]]
               for c,intervals in zip(cases,prep,strict=True)]
    return start,end,queue,details


def read(source):
    cores = json.loads((source/"topology.json").read_text())
    if not isinstance(cores,list) or len(cores)<16 or any(
            not isinstance(c,list) or not c or type(c[0])!=int or c[0]<0 for c in cores):
        raise ValueError("invalid topology")
    cpus = [group[0] for group in cores[:RANKS*TEAM]]
    if len(set(cpus))!=RANKS*TEAM:
        raise ValueError("duplicate CPU")
    queues, cases = [], []
    previous = 0
    with (source/"raw.csv").open(newline="") as f:
        data = csv.reader(f)
        for key in schedule():
            start,end,queue,detail = unpack(data,key,cpus)
            if start<=previous:
                raise ValueError("overlapping jobs")
            previous = end
            queues.append(queue)
            cases.extend(detail)
        if next(data,None) is not None:
            raise ValueError("extra records")
    return queues,cases


def compare(queues):
    groups = {m: [q for q in queues if q["mode"]==m] for m in MODES}
    for baseline,candidate in (("scatter","local"),("scatter","factor"),("local","factor")):
        pairs = list(zip(groups[baseline],groups[candidate],strict=True))
        for first in ("all",baseline,candidate):
            subset = [(a,b) for a,b in pairs if first=="all" or
                      (a["slot"]<b["slot"])==(first==baseline)]
            a,b = zip(*[(x["total_ms"],y["total_ms"]) for x,y in subset],strict=True)
            delta = [x-y for x,y in zip(a,b,strict=True)]
            ratios = [x/y for x,y in zip(a,b,strict=True)]
            loo = [median(a[:i]+a[i+1:])-median(b[:i]+b[i+1:]) for i in range(len(a))]
            yield [baseline,candidate,first,len(a),sum(x>0 for x in delta),
                   median(delta),median(ratios),mean(delta),
                   mean(x["prepare_ms"]-y["prepare_ms"] for x,y in subset),min(loo),max(loo)]


def report(source, output):
    queues,cases = read(source)
    summary = []
    for mode in MODES:
        selected = [q for q in queues if q["mode"]==mode]
        times = [q["total_ms"] for q in selected]
        summary.append([mode,len(times),median(times),p90(times),CASES*1000/median(times),
                        mean(times),*(mean(q[k] for q in selected) for k in TIMES)])
    output.mkdir(parents=True,exist_ok=True)
    save(output/"summary.csv",HEADER["summary"],summary)
    save(output/"cases.csv",HEADER["cases"],cases)
    save(output/"queues.csv",HEADER["queues"],([q[k] for k in HEADER["queues"]] for q in queues))
    save(output/"effects.csv",HEADER["effects"],compare(queues))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    report(args.source,args.output)
