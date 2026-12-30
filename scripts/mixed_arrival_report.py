"""Use one Linux monotonic clock and separate sampled from uninstrumented jobs."""
import argparse
from collections import defaultdict
import csv
import gzip
from pathlib import Path
from random import Random
from statistics import fmean, median

from mixed_arrival_run import (CANDIDATE, EVENTS, GATE, MODES, PHASES, REFERENCE,
                               marker, plan)
from mixed_cut_report import (Event, HEADERS as CUT, collect, decompose,
                              neighbors, overhead)
from mixed_factor_report import DRAWS, METRICS, SUMMARY, ci, stats
from mixed_hybrid_report import expect, read, write
from mixed_factor_run import JOBS
from mixed_split_report import POLL

PREFIX = "phase mode rank samples".split()
RANK = ("observed_us main_us peer_us main_last_pct exposed_us poll_all_pct "
        "ready_us wait_return_us recv_wait_us main_lag_us peer_lag_us "
        "last_main_pct last_peer_pct peer_before_obs_pct observed_p90_us "
        "recv_wait_p90_us lag_median_us peer_run_us main_exit_us").split()
SPAN = ("observed_us return_gap_us main_gap_us peer_gap_us arrival_us "
        "release_us outer_last_pct peer_last_pct").split()
RECEIPT = "start_lag_us post_us to_poll_us remaining_us wait_us".split()
SPAN += RECEIPT + [f"last_r{i}_pct" for i in range(4)]
HEADERS = dict(summary=SUMMARY,overhead=CUT["overhead"],
               reversal=("phase mode baseline group pairs solve_saved_us "
                         "observed_us return_gap_us main_gap_us peer_gap_us arrival_us "
                         "arrival_median_us r0_wait_us r3_wait_us "
                         "r0_main_lag_us r3_main_lag_us r0_peer_lag_us r3_peer_lag_us").split()+RECEIPT,
               timing=PREFIX+RANK,tails=["group",*PREFIX,*RANK],
               path="phase mode group samples".split()+SPAN,
               savings=("phase metric mode baseline saved_us pct low_pct high_pct "
                        "block1_pct block2_pct wins jobs median_job_us").split(),
               path_effects="phase mode baseline metric saved_us low_us high_us".split())


def verify_poll(path,modes=MODES):
    rows = read(path,POLL)
    if len(rows)!=len(modes)*4:
        raise ValueError("missing PMPI ranks")
    for j,row in enumerate(rows):
        rank = j%4
        n = 96*len(neighbors(rank))
        expect(row,mode=modes[j//4],rank=rank,steps=96,calls=n,extra_sweeps=0)
        if row["done"]>n or max(row["current"],row["previous"])>1e-12:
            raise ValueError("bad PMPI record")


def observed(rank,event,sweep,mask):
    # A sweep covers rank+1 (bit 0), rank-1 (bit 1), or both. Use
    # Waitall's return when any real request was not observed complete.
    live = (rank<3)+2*(rank>0)
    if mask<0 or mask & ~live or not event.posted_ns<=sweep<=event.ready_ns:
        raise ValueError("bad poll mask or timestamp")
    return sweep if mask==live else event.received_ns


def snapshot(events,polls):
    # Each process has its own end-of-step barrier. The latest arrival
    # across ranks is a diagnostic envelope, not a global synchronization.
    receipts = [observed(rank,e,*polls[rank]) for rank,e in enumerate(events)]
    origin = min(min(e.begin_ns,e.peer_begin_ns) for e in events)
    latest = max(receipts)
    returned = max(e.received_ns for e in events)
    main = max(e.arrive_ns for e in events)
    peer = max(e.peer_arrive_ns for e in events)
    last = max(main,peer)
    leave = max(max(e.leave_ns,e.peer_leave_ns) for e in events)
    spans = (latest-origin,returned-latest,main-returned,last-main)
    if min(spans)<0 or sum(spans)!=last-origin or leave<last:
        raise ValueError("invalid global span")
    ranks = []
    for rank,e in enumerate(events):
        sweep,mask = polls[rank]
        for other in neighbors(rank):
            bit = 1 if other>rank else 2
            deadline = sweep if mask & bit else e.received_ns
            if events[other].begin_ns>deadline:
                raise ValueError("observation precedes neighbor step")
        decompose(e)  # check event order, two barrier exits and both identities
        b,r,w,p = e.begin_ns,e.received_ns,e.peer_arrive_ns,e.arrive_ns
        obs = receipts[rank]
        exposed = max(0,r-max(e.ready_ns,w))
        ranks.append((obs-b,p-b,w-b,100*(p>w),exposed,100*(obs==sweep and
                      mask==((rank<3)+2*(rank>0))),e.ready_ns-b,r-b,r-e.ready_ns,
                      max(0,p-w),max(0,w-p),100*(p==last),100*(w==last),
                      100*(w<obs),w-e.peer_begin_ns,e.leave_ns-b))
    outer = any(last==max(events[i].arrive_ns,events[i].peer_arrive_ns) for i in (0,3))
    # Follow the actual rank of the final confirmation. The earliest
    # thread on any rank sets the origin. Break exact ties by rank.
    source = receipts.index(latest)
    e = events[source]
    sweep,mask = polls[source]
    early = mask==((source<3)+2*(source>0))
    stages = (e.begin_ns-origin,e.posted_ns-e.begin_ns,sweep-e.posted_ns,
              0 if early else e.ready_ns-sweep,0 if early else e.received_ns-e.ready_ns)
    if min(stages)<0 or sum(stages)!=latest-origin:
        raise ValueError("invalid receipt decomposition")
    return ranks,(*spans,last-origin,leave-last,100*outer,100*(peer>main),*stages,
                  *(100*(i==source) for i in range(4)))


def frames(reader,job,slot,mode,steps,elapsed):
    prev = None
    for step in steps:
        events,polls = [],[]
        for rank in range(4):
            row = next(reader,[])
            if len(row)!=len(EVENTS) or row[:5]!=[str(job),str(slot),mode,str(rank),str(step)]:
                raise ValueError("missing or reordered event")
            e = Event(*map(int,row[5:-2]))
            if prev and (prev[rank].leave_ns>e.begin_ns or prev[rank].peer_leave_ns>e.peer_begin_ns):
                raise ValueError("overlapping steps")
            if max(e.leave_ns,e.peer_leave_ns)>elapsed*1e9+1000:
                raise ValueError("sample outside solve")
            events.append(e)
            polls.append(tuple(map(int,row[-2:])))
        if not prev and min(min(e.begin_ns,e.peer_begin_ns) for e in events)!=0:
            raise ValueError("wrong clock origin")
        yield events,polls,snapshot(events,polls)
        prev = events


def samples(reader,job,slot,mode,offset,elapsed):
    return [row for _,_,row in frames(reader,job,slot,mode,range(offset+1,97,8),elapsed)]


def load(root,phase,probe,*,modes=MODES,schedule=plan,tag_for=marker,sample_reader=samples,
         event_fields=EVENTS):
    folder = root/(phase+("-probe" if probe else ""))
    gates = read(folder/"gate.csv",GATE)
    jobs = read(folder/"jobs.csv",JOBS)
    for i,(g,j) in enumerate(zip(gates,jobs,strict=True),1):
        expect(g,job=i)
        expect(j,attempt=g["windows"])
        if (not 1<=g["windows"]<=4500 or g["other_busy"]>1.5 or
                g["sibling_peak_busy"]>.25 or g["sibling_peak_busy"]>g["other_busy"]):
            raise ValueError("invalid guest load")
    def parse(reader):
        return collect(folder,phase,probe,reader,modes=modes,schedule=schedule,tag_for=tag_for,
                       sample_reader=sample_reader,event_fields=event_fields,max_attempts=4500)
    if not probe:
        return parse(None)
    with gzip.open(folder/"steps.csv.gz","rt",newline="") as f:
        return parse(csv.reader(f,strict=True))


def means(rows,names):
    return [fmean(col)/(1 if k.endswith("_pct") else 1000)
            for k,col in zip(names,zip(*rows,strict=True),strict=True)]


def rank_summary(rows):
    avg = means(rows,RANK[:14]+RANK[-2:])
    obs = stats(x[0] for x in rows)[1]/1000
    wait = stats(x[8] for x in rows)[1]/1000
    lag = median(x[1]-x[2] for x in rows)/1000
    return [*avg[:14],obs,wait,lag,*avg[-2:]]


def reversals(phase,traces,tables):
    # Same job, visit and sampled step offsets, different solves. These
    # conditional contrasts describe the observed reversal, not a causal test.
    def components(run):
        elapsed,points = run
        global_span = means([p for _,p in points],SPAN)
        ends = [fmean(r[i][k] for r,_ in points)/1000
                for k in (8,9,10) for i in (0,3)]
        return [elapsed*1e6,*global_span[:5],*ends,*global_span[8:13]]
    for m in MODES:
        if m==REFERENCE:
            continue
        pairs = [[a-b for a,b in zip(components(ref),components(alt),strict=True)]
                 for ref,alt in zip(traces[REFERENCE],traces[m],strict=True)]
        for group,subset in (("all",pairs),("faster",[t for t in pairs if t[0]>0]),
                             ("slower",[t for t in pairs if t[0]<0])):
            if not subset:
                continue
            average = [fmean(col) for col in zip(*subset,strict=True)]
            tables["reversal"].append([phase,m,REFERENCE,group,len(subset),*average[:6],
                median(d[5] for d in subset),*average[6:]])


def paths(phase,traces,tables):
    # The fastest/slowest ten sampled solves are descriptive slices only.
    # All sampled visits stay in the paired job estimates.
    by_job = {}
    for m in MODES:
        runs = traces[m]
        if len(runs)!=96:
            raise ValueError("bad number of traced solves")
        ordered = sorted(runs,key=lambda x:x[0])
        for group,batch in (("all",runs),("fast",ordered[:10]),("slow",ordered[-10:])):
            points = [s for _,steps in batch for s in steps]
            for i in range(4):
                row = [phase,m,i,len(points),*rank_summary([r[i] for r,_ in points])]
                if group=="all":
                    tables["timing"].append(row)
                else:
                    tables["tails"].append([group,*row])
            tables["path"].append([phase,m,group,len(points),*means([p for _,p in points],SPAN)])
        by_job[m] = [means([p for _,steps in runs[i:i+4] for _,p in steps],SPAN)
                     for i in range(0,len(runs),4)]
    rng = Random(8905+PHASES.index(phase))
    draws = [rng.choices(range(24),k=24) for _ in range(DRAWS)]
    for m in MODES:
        if m==REFERENCE:
            continue
        for k,key in enumerate(SPAN[:13]):
            if key.endswith("_pct"):
                continue
            diff = [a[k]-b[k] for a,b in zip(by_job[REFERENCE],by_job[m],strict=True)]
            dist = [fmean(diff[j] for j in ids) for ids in draws]
            tables["path_effects"].append([phase,m,REFERENCE,key,fmean(diff),*ci(dist)])


def cells(times,ids):
    return [stats(t for j in ids for t in times[j][i]) for i in range(len(times[0]))]


def timing(phase,times,errors,tables,*,modes=MODES,comparisons=None):
    blocks = (range(24),range(24,48))
    full = cells(times,range(48))
    parts = [cells(times,block) for block in blocks]
    within = [[stats(t) for t in job] for job in times]
    rng = Random(9001+PHASES.index(phase))
    boot = [cells(times,[rng.choice(block) for block in blocks for _ in block])
            for _ in range(DRAWS)]
    for i,m in enumerate(modes):
        tables["summary"].append([phase,m,len(times),sum(len(t[i]) for t in times),
                                  *(q/1000 for q in full[i]),errors[m]])
        for j,ref in enumerate(modes):
            if comparisons is not None and (i,j) not in comparisons:
                continue
            if comparisons is None and (i==j or (ref!=REFERENCE and m!=CANDIDATE)):
                continue
            for k,metric in enumerate(METRICS):
                def pct(q):
                    return 100*(1-q[i][k]/q[j][k])
                paired = [q[j][k]-q[i][k] for q in within]
                tables["savings"].append([phase,metric,m,ref,full[j][k]-full[i][k],
                    pct(full),*ci([pct(v) for v in boot]),*(pct(b) for b in parts),
                    sum(d>0 for d in paired),len(times),median(paired)])


def report(root,out):
    verify_poll(root/"poll.csv")
    tables = defaultdict(list)
    hashes = set()
    for phase in PHASES:
        prod,t,err,_,_ = load(root,phase,False)
        diag,off,diagnostic_error,on,traces = load(root,phase,True)
        hashes.add((prod,diag))
        if prod==diag or len(hashes)!=1:
            raise ValueError("wrong or changed executable")
        timing(phase,t,err,tables)
        paths(phase,traces,tables)
        reversals(phase,traces,tables)
        overhead(phase,off,on,diagnostic_error,tables,MODES)
    out.mkdir(exist_ok=True,parents=True)
    for name,header in HEADERS.items():
        if not tables[name] or any(len(row)!=len(header) for row in tables[name]):
            raise ValueError(f"bad table {name}")
        write(out/(name+".csv"),header,tables[name])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    report(args.root,args.out)
