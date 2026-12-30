"""Audit timestamps, counters, ownership and feedback, then compare whole solves."""
import argparse
import csv
from math import isfinite
from pathlib import Path
from statistics import median, mean, quantiles

from adaptive_report import transfer
from balance_report import save
from jitter_report import check_load
from round_run import SOLVE, MPI, THREAD, SPLIT, jobs
from stability_run import FOCUS, mad
from wave_report import p90, rho

KEYS = ("stage batch mode phase rep ms").split()
METRICS = ("worker_max_ms primary_max_ms wait_max_ms rank_mpi_ms late_ms other_mpi_ms "
           "late_peak_ms calls_max_ms cycles_lup ins_lup ipc misses_klup refs_klup "
           "voluntary involuntary off_max_ms cpu_over_ms major skew_rows changed reversed "
           "slow_worker_cpu slow_worker_rows slow_worker_ns_row slow_worker_involuntary "
           "slow_worker_wait_ms paired_primary_wait_ms paired_primary_mpi_ms").split()
STATS = "n p10_ms median_ms p90_ms p95_ms mad_ms mad_ratio max_ms".split()


def read(rows, kind, header, *key):
    fields = next(rows, [])
    if len(fields) != 1+len(header) or fields[:1+len(key)] != [kind, *map(str,key)]:
        raise ValueError(f"expected {kind} {key}")
    data = dict(zip(header, map(float, fields[1:]), strict=True))
    for k,v in data.items():
        if not isfinite(v) or (v<0 and k not in ("before","after")):
            raise ValueError(f"invalid {kind} {k}")
    return data


def feedback(row, mode, n):
    q = (n+1)//2
    current = row["before"]
    first = q-current
    a,b = row["primary"]/first, row["worker"]/(n-first)
    if min(a,b)<=0:
        raise ValueError("empty feedback sample")
    target = (n*b-min(row["exchange"],row["primary"]/12))/(a+b)
    shift = max(0 if mode=="nonnegative" else -(q//4),min(q//8,q-int(target+0.5)))
    return current if abs(shift-current)<q//32 else shift


def diagnostic(rows, rep, wall, mode, cpus):
    nx,ny,steps,ranks,team = FOCUS
    calls, team_rows = [], []
    n = ny//ranks
    q = n//team
    for rank in range(ranks):
        m = read(rows,"mpi",MPI,rep,rank)
        if (m["calls"] != 2*steps or not 0<m["longest"]<=m["pmpi"] or
                m["peak_gap"]>min(m["longest"],m["late"])+1e-8 or m["late"]>m["pmpi"]+1e-8):
            raise ValueError("inconsistent MPI timestamps")
        calls.append(m)
        pair = []
        for tid in range(team):
            t = read(rows,"thread",THREAD,rep,rank,tid)
            if (int(cpus[rank*team+tid]) != t["cpu"] or t["blocks"] != 23 or
                    t["enabled"] != t["running"] or min(t["running"],t["cycles"],t["instructions"])<=0 or
                    any(not t[k].is_integer() for k in ("voluntary","involuntary","minor","major",
                                                        "cycles","instructions","refs","misses","enabled"))):
                raise ValueError("invalid placement or counters")
            if (min(t["run"],t["elapsed"],t["compute"],t["primary"],t["worker"])<=0 or
                    t["elapsed"] > t["window"]+1e-6 or t["run"]>t["window"]*1.02 or
                    t["bulk"]+t["edge"]>t["wait"]+1e-6 or
                    t["compute"]+t["wait"]+t["exchange"]>t["elapsed"]+1e-6 or
                    (tid==0 and m["pmpi"]>t["exchange"]+1e-6) or (tid and t["exchange"])):
                raise ValueError("inconsistent thread times")
            pair.append(t)
        a,b = pair
        if (any(a[k]!=b[k] for k in ("elapsed","shift","probe_mpi","primary","worker"))
                or a["rows"]+b["rows"]!=n*steps):
            raise ValueError("inconsistent rank metadata")
        proposal = transfer(n,team,a["probe_mpi"],a["primary"],a["worker"])
        if a["shift"] != (min(proposal,q//8)+q//16+1)//2:
            raise ValueError("invalid initial decision")
        team_rows.extend(pair)
    if max(t["elapsed"] for t in team_rows)!=wall:
        raise ValueError("MPI maximum mismatch")

    shifts = [t["shift"] for t in team_rows[::2]]
    owners = [4*q]*ranks
    changed = reverse = 0
    remaining = steps-4
    if mode in ("feedback","periodic","nonnegative"):
        window = 2
        while remaining>window*4:
            for rank in range(ranks):
                s = read(rows,"split",SPLIT,rep,rank)
                if (s["blocks"]!=window or s["before"]!=shifts[rank]
                        or s["after"]!=feedback(s,mode,n)):
                    raise ValueError("invalid row transfer")
                owners[rank] += window*4*(q-shifts[rank])
                changed += int(s["before"]!=s["after"])
                reverse += int(s["after"]<0)
                shifts[rank] = s["after"]
            remaining -= window*4
            if mode!="periodic":
                break
            window = 4
    for r,t in enumerate(team_rows[::2]):
        if t["rows"] != owners[r] + remaining*(q-shifts[r]):
            raise ValueError("reconstructed primary rows disagree")

    def total(key):
        return sum(t[key] for t in team_rows)
    def mpi(key):
        return mean(m[key] for m in calls)*1000
    # Match the slowest worker to its own rank before aggregating rounds.
    i = max(range(1, len(team_rows), 2), key=lambda j: team_rows[j]["compute"])
    slow, primary = team_rows[i], team_rows[i-1]
    cycles = total("cycles")
    lup = nx*ny*steps
    return (1000*max(t["compute"] for t in team_rows[1::2]),
            1000*max(t["compute"] for t in team_rows[::2]),
            1000*max(t["wait"] for t in team_rows),mpi("pmpi"),mpi("late"),
            mpi("pmpi")-mpi("late"),1000*max(m["peak_gap"] for m in calls),
            1000*max(m["longest"] for m in calls),cycles/lup,total("instructions")/lup,
            total("instructions")/cycles,1000*total("misses")/lup,1000*total("refs")/lup,
            total("voluntary"),total("involuntary"),
            1000*max(max(0,t["window"]-t["run"]) for t in team_rows),
            1000*max(max(0,t["run"]-t["window"]) for t in team_rows),total("major"),
            max(shifts)-min(shifts),changed,reverse,
            slow["cpu"],slow["rows"],1e9*slow["compute"]/slow["rows"],slow["involuntary"],
            1000*slow["wait"],1000*primary["wait"],1000*primary["exchange"])


def stage_rows(root, stage):
    folder = root/stage/"raw"
    todo = list(jobs(stage))
    loads = check_load(folder,"spread",[(ph,name,*FOCUS) for name,ph,_,_ in todo])
    for (name,phase,mode,n),load in zip(todo,loads,strict=True):
        with (folder/(name+".csv")).open(newline="") as f:
            rows=csv.reader(f)
            for rep in range(1,n+1):
                row=read(rows,"solve",SOLVE,rep)
                if not 0 < row["seconds"] < load["duration"] or max(row["current_diff"],row["previous_diff"])>1e-12:
                    raise ValueError("bad time or field")
                data = diagnostic(rows,rep,row["seconds"],mode,load["cpus"].split("|")) if phase=="diag" else ()
                yield (stage,name,mode,phase,rep,1000*row["seconds"],*data)
            if next(rows,None) is not None:
                raise ValueError("trailing samples")

def stats(t):
    q = quantiles(t,n=20,method="inclusive")
    return (len(t),q[1],median(t),p90(t),q[-1],mad(t)*median(t),mad(t),max(t))


def summarize(root):
    entries = []
    for stage in ("survey","screen","confirm"):
        entries.extend(stage_rows(root,stage))
    records = [v for v in entries if v[3]=="diag"]
    tables = {"rounds": (KEYS+METRICS,records),
              "time": (KEYS,[v for v in entries if v[3]=="time"])}
    summary, by_job, details = [], [], []
    continuous = [k for k in ["ms",*METRICS] if k != "slow_worker_cpu"]
    for stage,mode,phase in sorted(set((r[0],r[2],r[3]) for r in entries)):
        subset = [r for r in entries if (r[0],r[2],r[3])==(stage,mode,phase)]
        summary.append((stage,mode,phase,*stats([r[5] for r in subset])))
        for name in sorted(set(r[1] for r in subset)):
            by_job.append((stage,mode,phase,name,*stats([r[5] for r in subset if r[1]==name])))
        if phase=="diag":
            details.append((stage,mode,len(subset),*(median(col) for k,col in zip(KEYS+METRICS,zip(*subset),strict=True) if k in continuous)))
    tags = ["stage","mode","phase"]
    tables["summary"] = (tags+STATS,summary)
    tables["batches"] = (tags+["batch"]+STATS,by_job)
    tables["diagnostics"] = (["stage","mode","n"]+continuous,details)
    baseline = sorted((v for v in records if v[0]=="survey"),key=lambda v:v[5])
    q = len(baseline)//4
    groups = [baseline[:q],baseline[q:-q],baseline[-q:]]
    contrasts = []
    wall = [v[5] for v in baseline]
    for i,k in enumerate(["ms",*METRICS],5):
        if k == "slow_worker_cpu":  # CPU labels are categorical
            continue
        cols = [median(r[i] for r in group) for group in groups]
        contrasts.append((k,*cols,rho(wall,[r[i] for r in baseline])))
    tables["groups"] = (["metric","fast","middle","slow","spearman_ms"],contrasts)
    return tables


def report(root, out):
    tables = summarize(root)
    out.mkdir(parents=True,exist_ok=True)
    for name,(header,rows) in tables.items():
        save(out/(name+".csv"),header,rows)
    for stage,mode,phase,n,_,med,tail,_,_,spread,_ in tables["summary"][1]:
        print(stage,mode,phase,n,f"median={med:.2f} ms P90={tail:.2f} ms relative MAD={spread:.2%}")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    report(args.directory,args.output)
