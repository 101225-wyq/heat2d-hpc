"""Audit cut completion and two-thread barrier intervals, separately from production timings."""
import argparse
from collections import defaultdict
import csv
import gzip
from math import isfinite
from pathlib import Path
from random import Random
import re
from statistics import fmean

from mixed_cut_run import EVENTS, JOBS, MODES, PHASES, RECORD, marker, plan
from mixed_factor_report import (CHECKS, DRAWS, EFFECTS, METRICS, SUMMARY,
                                 analyze, cells, ci, contrasts, stats)
from mixed_hybrid_report import expect, read, write
from mixed_wave_report import Event, check_gate, neighbors

DURATIONS = ("cut_us done_us lag_us main_last_pct before_us recv_us exposed_us "
             "after_us early_us common_us exit_us wait_us").split()
DETAIL = ("post_us work_poll_us recv_wait_us send_wait_us peer_work_us "
          "hidden_pct last_cut_pct last_arrive_pct").split()
HEAD = "phase mode rank samples".split()
HEADERS = dict(summary=SUMMARY, effects=EFFECTS, blocks=CHECKS, timing=HEAD+DURATIONS,
               stages=HEAD+DETAIL,
               distribution=("phase mode stage samples median_us p90_us max_us "
                             "top_n top_share_pct remainder_mean_us").split(),
               drivers="phase stage effect saved_us low_us high_us omit_min_us omit_max_us".split(),
               tails=["group",*HEAD,*DURATIONS,*DETAIL],
               overhead=("phase mode metric jobs pairs off_ms sampled_ms "
                         "increase_pct low_pct high_pct max_error").split())


def decompose(e):
    """All differences in ns here. The two wall-clock identities hold per sample."""
    h,r,c,p,w = e.ready_ns,e.received_ns,e.edges_ns,e.arrive_ns,e.peer_arrive_ns
    if (min(e)<0 or tuple(sorted(e[:8]))!=e[:8] or e.test_ns
            or not e.peer_begin_ns<=w<=e.peer_leave_ns
            or min(e.leave_ns,e.peer_leave_ns)<max(p,w)):
        raise ValueError("bad sampled step or barrier")
    before = max(0,h-w)
    recv = max(0,r-max(w,h))
    exposed = max(0,c-max(w,r))
    after = max(0,p-max(w,c))
    early = max(0,w-p)
    common = min(e.leave_ns,e.peer_leave_ns)-max(p,w)
    gap = abs(e.leave_ns-e.peer_leave_ns)
    wait = (e.leave_ns-p)+(e.peer_leave_ns-w)
    if before+recv+exposed+after!=max(0,p-w) or wait!=abs(p-w)+2*common+gap:
        raise ValueError("invalid barrier attribution")
    return (c-r,c-e.begin_ns,p-w,int(p>w),before,recv,exposed,after,
            early,common,gap,wait/2,e.posted_ns-e.begin_ns,h-e.posted_ns,r-h,
            e.sent_ns-c,w-e.peer_begin_ns,int(w>=c))


def samples(reader,job,slot,mode,offset,elapsed):
    result = []
    prev = None
    for step in range(offset+1,97,8):
        events = []
        for rank in range(4):
            row = next(reader,[])
            if len(row)!=len(EVENTS) or row[:5]!=[str(job),str(slot),mode,str(rank),str(step)]:
                raise ValueError("missing or reordered sample")
            e = Event(*map(int,row[5:]))
            if prev and (prev[rank].leave_ns>e.begin_ns or prev[rank].peer_leave_ns>e.peer_begin_ns):
                raise ValueError("overlapping sampled steps")
            events.append(e)
        if not prev and min(min(e.begin_ns,e.peer_begin_ns) for e in events)!=0:
            raise ValueError("wrong clock origin")
        last_cut = max(e.edges_ns for e in events)
        last_arrival = max(max(e.arrive_ns,e.peer_arrive_ns) for e in events)
        for rank,e in enumerate(events):
            if (any(events[n].begin_ns>e.received_ns for n in neighbors(rank))
                    or max(e.leave_ns,e.peer_leave_ns)>elapsed*1e9+1000):
                raise ValueError("inconsistent cross-rank trace")
            result.append((rank,(*decompose(e),int(e.edges_ns==last_cut),
                                 int(max(e.arrive_ns,e.peer_arrive_ns)==last_arrival))))
        prev = events
    return result


def collect(folder,phase,probe,reader,*,modes=MODES,schedule=plan,tag_for=marker,
            sample_reader=samples,event_fields=EVENTS,max_attempts=30):
    env = (folder/"environment.txt").read_text()
    signatures = re.findall(r"^SHA256 ([0-9a-f]{64})$",env,re.M)
    for tag in (tag_for(phase,probe),"CPUs [0, 2, 4, 6, 8, 10, 12, 14]",
                "OMP_WAIT_POLICY=ACTIVE","8 warmup steps, 96 timed steps; reset from the same seed"):
        if tag not in env or len(signatures)!=1:
            raise ValueError("bad environment")
    jobs = read(folder/"jobs.csv",JOBS)
    errors = dict.fromkeys(modes,0.)
    times = []
    sampled = defaultdict(list)
    traces = defaultdict(list)
    with (folder/"records.csv").open(newline="") as f:
        records = csv.reader(f,strict=True)
        if next(records,[])!=RECORD or (probe and next(reader,[])!=event_fields):
            raise ValueError("invalid header")
        for (job,block,cases),info in zip(schedule(phase,probe),jobs,strict=True):
            expect(info,job=job,block=block)
            check_gate(info,max_attempts)
            plain = {m:[] for m in modes}
            total = 0.
            for slot,(m,v) in enumerate(cases,1):
                raw = next(records,[])
                if len(raw)!=len(RECORD) or raw[:4]!=[str(job),str(slot),m,str(v)]:
                    raise ValueError("bad slot or phase")
                t,wall,x,y = map(float,raw[4:])
                if (not 0<t<=wall or not isfinite(wall) or
                        not (0<=x<=1e-12 and 0<=y<=1e-12)):
                    raise ValueError("invalid solve")
                errors[m] = max(x,y,errors[m])
                total += wall
                if v<0:
                    plain[m].append(t*1e6)
                else:
                    sampled[m,job].append(t*1e6)
                    traces[m].append((t,sample_reader(reader,job,slot,m,v,t)))
            if total>info["job_s"]+1e-6:
                raise ValueError("impossible job time")
            times.append(list(plain.values()))
        if next(records,None) is not None or (probe and next(reader,None) is not None):
            raise ValueError("extra trials or timestamps")
    return signatures[0],times,errors,sampled,traces


def load(root,phase,probe):
    if not probe:
        return collect(root/phase,phase,False,None)
    folder = root/(phase+"-probe")
    with gzip.open(folder/"steps.csv.gz","rt",newline="") as f:
        return collect(folder,phase,True,csv.reader(f,strict=True))


def estimate(times,ids):
    for metric,values in zip(METRICS,zip(*cells(times,ids),strict=True),strict=True):
        candidate,base,_,_,tuned = values
        for name,delta in contrasts(*values).items():
            if not name.endswith("_vs_direct"):
                yield (metric,name),(delta,100*delta/base)
        for name,ref in (("balance_vs_tuned",tuned),("balance_vs_wide",base)):
            yield (metric,name),(ref-candidate,100*(ref-candidate)/ref)

def overhead(phase,times,sampled,errors,tables,modes=MODES):
    # Match on the same binary, job, kernel and visit. The plain-only
    # production campaigns are never used to estimate probe cost.
    jobs = range(len(times))
    for i,m in enumerate(modes):
        rng = Random(8601+PHASES.index(phase))
        def pair(ids):
            off = stats(t for j in ids for t in times[j][i])
            on = stats(t for j in ids for t in sampled[m,j+1])
            return [(x/1000,y/1000,100*(y/x-1)) for x,y in zip(off,on)]
        estimates = pair(jobs)
        draws = [pair([rng.choice(jobs) for j in jobs]) for _ in range(DRAWS)]
        for k,metric in enumerate(METRICS):
            tables["overhead"].append([phase,m,metric,len(jobs),sum(len(x[i]) for x in times),
                                       *estimates[k],*ci([d[k][2] for d in draws]),errors[m]])


def attribution(phase,traces,tables):
    """Contrasts of MEAN durations on matched probe jobs. No quantile additivity."""
    # Traces are still in job order, four visits per mode in every job.
    # Each job has the same number of steps, ranks and observations per visit.
    jobs = range(len(traces[MODES[0]])//4)
    groups = [[list(zip(*(row for _,steps in traces[m][4*j:4*j+4]
                          for _,row in steps))) for m in MODES] for j in jobs]
    terms = ("cut","face","interaction","balance_vs_tuned")
    rng = Random(8501+PHASES.index(phase))
    draws = [[rng.choice(jobs) for _ in jobs] for _ in range(DRAWS)]
    for i,key in enumerate(DURATIONS+DETAIL):
        if not key.endswith("_us"):
            continue
        changes = []
        for group in groups:
            b,w,c,f,t = (fmean(row[i])/1000 for row in group)
            changes.append((w-c,w-f,c+f-w-t,t-b))
        for name,delta in zip(terms,zip(*changes),strict=True):
            dist = [sum(delta[j] for j in ids)/len(jobs) for ids in draws]
            omit = [(sum(delta)-v)/(len(jobs)-1) for v in delta]
            tables["drivers"].append([phase,key,name,fmean(delta),*ci(dist),min(omit),max(omit)])


def distribution(phase,traces,tables):
    # Same sample count per mode. Use ceil(n/100) to retain the most
    # extreme one percent, including the last fractional observation.
    for m,trials in traces.items():
        events = [row for _,steps in trials for _,row in steps]
        for key,values in zip(DURATIONS+DETAIL,zip(*events),strict=True):
            if key.endswith("_pct") or key=="lag_us":
                continue
            seq = sorted(t/1000 for t in values)
            k = (len(seq)+99)//100
            total = sum(seq)
            fraction = 100*sum(seq[-k:])/total if total>0 else 0.
            tables["distribution"].append([phase,m,key,len(seq),*stats(seq),seq[-1],k,
                                           fraction,fmean(seq[:-k])])


def breakdown(phase,traces,tables):
    for m in MODES:
        trials = sorted(traces[m],key=lambda pair:pair[0])
        # Group whole sampled solves by their own advance time, never by
        # the duration of an adjacent (different) uninstrumented solve.
        n = len(trials)//10
        for group,batch in (("all",trials),("central",trials[2*n:8*n]),("slow",trials[-n:])):
            groups = defaultdict(list)
            for _,events in batch:
                for rank,row in events:
                    groups[rank].append(row)
                    groups["all"].append(row)
            for rank,data in groups.items():
                head = [phase,m,rank,len(data)]
                values = [fmean(col)*100 if key.endswith("_pct") else fmean(col)/1000
                          for key,col in zip(DURATIONS+DETAIL,zip(*data),strict=True)]
                if group=="all":
                    tables["timing"].append(head+values[:len(DURATIONS)])
                    tables["stages"].append(head+values[len(DURATIONS):])
                else:
                    tables["tails"].append([group]+head+values)


def report(source,output):
    tables = defaultdict(list)
    binaries = set()
    for phase in PHASES:
        sig,times,errors,_,_ = load(source,phase,False)
        diag,off,probe_errors,sampled,traces = load(source,phase,True)
        if sig==diag:
            raise ValueError("expected separate diagnostic binary")
        binaries.add((sig,diag))
        analyze(phase,times,errors,tables,modes=MODES,estimator=estimate)
        overhead(phase,off,sampled,probe_errors,tables)
        distribution(phase,traces,tables)
        attribution(phase,traces,tables)
        breakdown(phase,traces,tables)
    if len(binaries)!=1:
        raise ValueError("binary mismatch across phases")
    output.mkdir(exist_ok=True,parents=True)
    for name,header in HEADERS.items():
        write(output/(name+".csv"),header,tables[name])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    report(args.source,args.output)
