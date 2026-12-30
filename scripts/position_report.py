"""Verify every position and both time layers before summarising the front experiment."""
import argparse
import csv
import json
from collections import defaultdict
from itertools import groupby
from pathlib import Path
from statistics import median, quantiles

from balance_report import save
from front_report import diagnose, read
from jitter_report import check_load
from position_run import CODES, STAGES, jobs, mapping
from round_run import SOLVE
from stability_run import FOCUS
from wave_report import p90

STATS = "n p10_ms median_ms p90_ms over100 max_run".split()
HEADER = {
    "summary": ["stage","code",*STATS],
    "batches": ["stage","job","code",*STATS],
    "census": ("stage job rep code ms rank tid cpu ns_row first_ns_row compute_ms wait_ms "
               "mpi_ms late_ms ipc involuntary").split(),
    "runs": "stage job start end length codes median_ms".split(),
    "transitions": ("stage job rep before after swap prev_ms ms cutoff n_hot follow_cpu "
                    "follow_thread follow_rank follow_other_tid next_hot both").split(),
    "persistence": ("stage swap cutoff subset boundaries contributing_jobs n_hot cpu thread "
                    "rank_any both neither loo_min_gap loo_max_gap").split(),
    "factors": "factor id n median_ns_row p90_ns_row over4000 first_over4000".split(),
    "effects": ("stage metric baseline candidate saving batches wins loo_min loo_max loo_wins").split(),
    "pairs": "stage job pair first baseline_ms candidate_ms saving".split(),
}


def stats(runs):
    times = [t for run in runs for t in run]
    # A run stops on a different map, a fast solve, or a job boundary.
    return (len(times),quantiles(times,n=10,method="inclusive")[0],median(times),p90(times),
            sum(t>100 for t in times),max((len(r) for r in runs if min(r)>100),default=0))


def blocks(samples, key):
    for group,rows in groupby(samples,key):
        yield group,list(rows)


def profile(rows, stage, name, rep, code, seconds, cpus, tables):
    scratch = defaultdict(list)
    team = diagnose(rows,(stage,name,rep,"8,24"),seconds,cpus,scratch)
    costs = {}
    for i,t in enumerate(team):
        r,tid = divmod(i,2)
        cost = t["compute"]*1e9/t["rows"]
        first = scratch["intervals"][r][8+tid]
        mpi,late = scratch["ranks"][r][10:12]
        costs[r,tid] = (cpus[i],cost)
        tables["census"].append((stage,name,rep,code,seconds*1000,r,tid,cpus[i],cost,first,
            t["compute"]*1e3,t["wait"]*1e3,mpi if tid==0 else 0,late if tid==0 else 0,
            t["instructions"]/t["cycles"],int(t["involuntary"])))
    return costs


def transition(stage, name, rep, prev, curr, tables):
    # In track use only the boundary between the third reference and
    # the first treatment. Include the no-change control on equal terms.
    if stage=="track" and rep%6!=4:
        return
    old,x,u = prev
    new,y,v = curr
    if stage=="cross" and old==new:
        return
    same_pair = u[0,0][0] in (v[0,0][0],v[0,1][0])
    same_role = any(u[0,0][0]==v[r,0][0] for r in range(4))
    swap = ("none" if same_role else "role") if same_pair else ("rank" if same_role else "both")
    for cutoff in (3800,4000,4200):
        hot = {k for k in u if u[k][1]>cutoff}
        after = {k for k in v if v[k][1]>cutoff}
        cpus = {v[k][0] for k in after}
        tables["transitions"].append((stage,name,rep,old,new,swap,x,y,cutoff,len(hot),
            sum(u[k][0] in cpus for k in hot),len(hot & after),
            sum((r,0) in after or (r,1) in after for r,_ in hot),
            sum((r,1-t) in after for r,t in hot),len(after),
            sum(u[k][0] in cpus and k in after for k in hot)))


def persistence(tables):
    # Counts can overlap: different threads may be slow at both destinations.
    bins = defaultdict(list)
    for row in tables["transitions"]:
        t = dict(zip(HEADER["transitions"],row,strict=True))
        key = t["stage"],t["swap"],t["cutoff"]
        bins[key+("all",)].append(t)
        if min(t["prev_ms"],t["ms"])>100:
            bins[key+("slow",)].append(t)
    for key,rows in bins.items():
        n,cpu,thread,rank,both = (sum(t[k] for t in rows) for k in
                                   ("n_hot","follow_cpu","follow_thread","follow_rank","both"))
        ids = {t["job"] for t in rows if t["n_hot"]}
        gaps = []
        for j in ids:
            others = [t for t in rows if t["job"]!=j]
            count = sum(t["n_hot"] for t in others)
            if count:
                gaps.append(sum(t["follow_cpu"]-t["follow_thread"] for t in others)/count)
        tables["persistence"].append((*key,len(rows),len(ids),n,cpu,thread,rank,both,
                                      n-cpu-thread+both,min(gaps,default=""),max(gaps,default="")))
    factors = defaultdict(list)
    for row in tables["census"]:
        if row[0]=="cross":
            for key in ("cpu","rank","tid"):
                factors[key,row[HEADER["census"].index(key)]].append(row[8:10])
    for key,rows in sorted(factors.items()):
        times,first = zip(*rows,strict=True)
        tables["factors"].append((*key,len(rows),median(times),p90(times),
                                  sum(x>4000 for x in times),sum(x>4000 for x in first)))


def collect(source, stage, choice, tables, groups, versions):
    root = source/stage
    plan = list(jobs(stage,choice))
    if json.loads((root/"jobs.json").read_text())!=[list(job) for job in plan]:
        raise ValueError("unexpected job plan")
    raw = root/"raw"
    if {p.stem for p in raw.glob("*.csv")}!={j[0] for j in plan}|{"load"}:
        raise ValueError("missing or extra job")
    info = (root/"environment.txt").read_text().splitlines()
    if len(info)<9 or info[6]!="adaptive-block8 steps=8,24 cap=normal" or not info[7]:
        raise ValueError("missing kernel identity")
    if stage!="static":
        versions.add(info[7])
        if len(versions)!=1:
            raise ValueError("binary changed")
    loads = check_load(raw,"front",[(phase,k,*FOCUS) for k,phase,_,_ in plan],
                       lambda cpus,k:mapping(cpus,k[-1]))
    base = [g[0] for g in json.loads((root/"topology.json").read_text())[:8]]
    for (name,phase,initial,seq),load in zip(plan,loads,strict=True):
        if mapping(base,initial)!=list(map(int,load["cpus"].split("|"))):
            raise ValueError("incorrect initial placement")
        samples = []
        with (raw/(name+".csv")).open(newline="") as f:
            rows = csv.reader(f)
            for rep,code in enumerate(seq,1):
                cpus = mapping(base,code)
                if stage not in ("static","fixed"):
                    if next(rows,[])!=["place",str(rep),code,*map(str,cpus)]:
                        raise ValueError("observed CPU map does not match plan")
                solve = read(rows,"solve",SOLVE,rep)
                wall = solve["seconds"]
                if wall<=0 or solve["current_diff"] or solve["previous_diff"]:
                    raise ValueError("bad solve time or nonzero field difference")
                costs = profile(rows,stage,name,rep,code,wall,cpus,tables) if phase=="diag" else None
                item = (code,wall*1000,costs)
                if samples and stage in ("cross","track","rotate","flip"):
                    transition(stage,name,rep,samples[-1],item,tables)
                samples.append(item)
            if next(rows,None) is not None:
                raise ValueError("extra record")
        local = defaultdict(list)
        for (code,_),run in blocks(samples,lambda s:(s[0],s[1]>100)):
            local[code].append([s[1] for s in run])
        for code,runs in local.items():
            tables["batches"].append((stage,name,code,*stats(runs)))
            groups[stage,code][int(name[:-1])] = runs
        for slow,run in blocks(list(enumerate(samples,1)),lambda z:z[1][1]>100):
            if slow:
                tables["runs"].append((stage,name,run[0][0],run[-1][0],len(run),
                                       "".join(x[0] for _,x in run),median(x[1] for _,x in run)))
        if stage in ("paired","repeat"):
            for i in range(0,len(samples),2):
                pair = {c:t for c,t,_ in samples[i:i+2]}
                a,b = pair["A"],pair[choice]
                tables["pairs"].append((stage,name,i//2+1,samples[i][0],a,b,1-b/a))
    return base


def combined(samples, omit=None):
    return [t for i,runs in samples.items() if i!=omit for run in runs for t in run]


def candidate(groups):
    base = combined(groups["screen","A"])
    def score(code):
        times = combined(groups["screen",code])
        return max(median(times)/median(base),p90(times)/p90(base))
    return min(CODES[1:],key=score)


def effects(stage,choice,groups,tables):
    a,b = groups[stage,"A"],groups[stage,choice]
    if a.keys()!=b.keys():
        raise ValueError("incomplete comparison")
    for metric in (median,p90):
        x,y = metric(combined(a)),metric(combined(b))
        wins = sum(metric(combined({k:b[k]}))<metric(combined({k:a[k]})) for k in a)
        loo = [1-metric(combined(b,k))/metric(combined(a,k)) for k in a]
        tables["effects"].append((stage,metric.__name__,x,y,1-y/x,len(a),wins,min(loo),max(loo),
                                  sum(v>0 for v in loo)))


def report(source, output):
    groups = defaultdict(dict)
    tables = {k:[] for k in HEADER}
    choice = None
    versions = set()
    base = None
    for stage in STAGES:
        cpus = collect(source,stage,choice,tables,groups,versions)
        if base is not None and base!=cpus:
            raise ValueError("different front CPU set")
        base = cpus
        if stage=="screen":
            choice = candidate(groups)
            print("screen choice",choice)
        if stage in ("paired","fixed","repeat"):
            effects(stage,choice,groups,tables)
    for (stage,code),data in groups.items():
        row = stats([run for runs in data.values() for run in runs])
        tables["summary"].append((stage,code,*row))
        print(stage,code,row[0],f"median {row[2]:.2f} P90 {row[3]:.2f} >100 {row[4]} max run {row[5]}")
    persistence(tables)
    output.mkdir(parents=True,exist_ok=True)
    for name,header in HEADER.items():
        save(output/(name+".csv"),header,tables[name])


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path,nargs="?")
    p.add_argument("--select",action="store_true",help="print candidate from screen only")
    args = p.parse_args()
    if args.select:
        samples = defaultdict(dict)
        collect(args.source,"screen",None,{k:[] for k in HEADER},samples,set())
        print(candidate(samples))
    elif args.output is not None:
        report(args.source,args.output)
    else:
        p.error("supply an output directory or --select")
