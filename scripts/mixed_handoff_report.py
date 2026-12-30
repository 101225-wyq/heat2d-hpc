"""Attribute the next primary start to timestamps on the same pair of lanes."""
import argparse
from collections import defaultdict
from pathlib import Path
from random import Random
from statistics import fmean

import mixed_arrival_report as base
from mixed_cut_report import overhead
from mixed_factor_report import DRAWS, ci, stats
from mixed_handoff_run import MODES, PHASES, adjacent, marker, plan
from mixed_hybrid_report import write

# Change only the gate, then only the outer quota. Positive means saved.
COMPARISONS = ((2,0),(3,1),(1,0),(3,2))
NAMES = ("arrival_delta_us release_delta_us exit_delta_us gap_delta_us skew_us "
         "after_us observed_us local_release_us local_exit_us handoff_us "
         "spread_us confirm_start_us confirm_post_us confirm_poll_us "
         "confirm_rest_us confirm_wait_us prior_start_delta_us prior_span_delta_us "
         "same_rank_pct last_outer_pct "
         "first_peer_pct overlap_pct").split()
HEADER = "phase mode samples".split()+NAMES+["skew_p90_us","observed_p90_us"]
HEADERS = {k:base.HEADERS[k] for k in ("summary","savings","overhead")}
HEADERS.update(transitions=HEADER,tails=["group",*HEADER],
               effects="phase mode baseline metric saved_us low_us high_us".split(),
               ranks=("phase mode rank samples last_primary_pct last_confirm_pct "
                      "start_us release_us main_extra_us main_gap_us lag_us "
                      "confirmed_us from_main_us").split())


def transition(prev,current,path):
    # For each lane, begin = previous last local arrival + release to
    # first local exit + further delay to this lane's exit + loop gap.
    lanes = []
    for p,c in zip(prev,current,strict=True):
        arrival = max(p.arrive_ns,p.peer_arrive_ns)
        first = min(p.leave_ns,p.peer_leave_ns)
        for end,start in ((p.leave_ns,c.begin_ns),(p.peer_leave_ns,c.peer_begin_ns)):
            if arrival>first or end>start:
                raise ValueError("invalid step handoff")
            lanes.append((arrival,first-arrival,end-first,start-end))
    starts = list(map(sum,lanes))
    f = starts.index(min(starts))
    r = max(range(0,8,2),key=starts.__getitem__)
    delta = [a-b for a,b in zip(lanes[r],lanes[f],strict=True)]
    skew = starts[r]-starts[f]
    observed = path[0]
    # Receipt decomposition follows the last confirming rank. This may
    # differ from r, so after is an envelope interval, not a local wait.
    source = path[13:].index(100)
    if (sum(delta)!=skew or observed<skew or sum(path[8:13])!=observed
            or path[8]!=starts[2*source]-starts[f]):
        raise ValueError("inconsistent transition")
    spread = max(a[0] for a in lanes)-min(a[0] for a in lanes)
    release = fmean(l[1] for l in lanes)
    exit_gap = sum(l[2] for l in lanes)/4
    handoff = fmean(l[3] for l in lanes)
    overlap = any(c.begin_ns<p.peer_leave_ns or c.peer_begin_ns<p.leave_ns
                  for p,c in zip(prev,current,strict=True))
    # Keep the same two ranks even if their order changed in step n.
    local = [min(e.begin_ns,e.peer_begin_ns) for e in prev]
    inherited = local[r//2]-local[f//2]
    span = (lanes[r][0]-local[r//2])-(lanes[f][0]-local[f//2])
    if inherited+span!=delta[0]:
        raise ValueError("inconsistent arrival")
    point = (*delta,skew,observed-skew,observed,release,exit_gap,handoff,spread,
             *path[8:13],inherited,span,100*(r//2==source),100*(r//2 in (0,3)),100*(f%2),100*overlap)
    return point,lanes,r//2,source


def samples(reader,job,slot,mode,offset,elapsed):
    seq = base.frames(reader,job,slot,mode,adjacent(offset),elapsed)
    pairs = []
    for previous,following in zip(seq,seq,strict=True):
        prev,_,_ = previous
        current,_,(local,path) = following
        point,lanes,r,source = transition(prev,current,path)
        ranks = []
        origin = min(map(sum,lanes))
        for i,lane in enumerate(lanes[::2]):
            lag = sum(lane)-origin
            duration = local[i][0]
            ranks.append((100*(i==r),100*(i==source),lag,*lane[1:],
                          lane[0]-min(l[0] for l in lanes),lag+duration,duration))
        pairs.append((point,ranks))
    return pairs


def describe(phase,traces,tables):
    jobs = {}
    for mode in MODES:
        runs = traces[mode]
        if len(runs)!=96 or sum(len(pairs) for _,pairs in runs)!=1140:
            raise ValueError("missing step pairs")
        ordered = sorted(runs,key=lambda x:x[0])
        for group,batch in (("all",runs),("fast",ordered[:10]),("slow",ordered[-10:])):
            points = [p for _,pairs in batch for p,_ in pairs]
            tails = [stats(p[i] for p in points)[1]/1000 for i in (4,6)]
            row = [phase,mode,len(points),*base.means(points,NAMES),*tails]
            if group=="all":
                tables["transitions"].append(row)
                for i in range(4):
                    rows = [r[i] for _,pairs in batch for _,r in pairs]
                    tables["ranks"].append([phase,mode,i,len(rows),
                        *base.means(rows,HEADERS["ranks"][4:])])
            else:
                tables["tails"].append([group,*row])
        # Last offset has eleven pairs, all others twelve. Preserve each
        # job's denominator when resampling matched jobs across modes.
        jobs[mode] = []
        for j in range(0,len(runs),4):
            pts = [p for _,pairs in runs[j:j+4] for p,_ in pairs]
            jobs[mode].append((len(pts),list(map(sum,zip(*pts,strict=True)))))
    rng = Random(9105+PHASES.index(phase))
    counts = [n for n,_ in jobs[MODES[0]]]
    draws = [rng.choices(range(24),k=24) for _ in range(DRAWS)]
    weights = [sum(counts[j] for j in ids)*1000 for ids in draws]
    for i,j in COMPARISONS:
        mode,ref = MODES[i],MODES[j]
        if any([n for n,_ in jobs[m]]!=counts for m in (mode,ref)):
            raise ValueError("unmatched offsets")
        for k,key in enumerate(NAMES):
            if key.endswith("_pct"):
                continue
            diff = [a[k]-b[k] for (_,a),(_,b) in zip(jobs[ref],jobs[mode],strict=True)]
            dist = [sum(diff[u] for u in ids)/weight for ids,weight in zip(draws,weights)]
            tables["effects"].append([phase,mode,ref,key,sum(diff)/sum(counts)/1000,*ci(dist)])


def report(root,out):
    base.verify_poll(root/"poll.csv",MODES)
    tables = defaultdict(list)
    hashes = set()
    options = dict(modes=MODES,schedule=plan,tag_for=marker,sample_reader=samples)
    for phase in PHASES:
        prod,t,err,_,_ = base.load(root,phase,False,**options)
        diag,off,diagnostic_error,on,traces = base.load(root,phase,True,**options)
        hashes.add((prod,diag))
        if prod==diag or len(hashes)!=1:
            raise ValueError("wrong or changed executable")
        base.timing(phase,t,err,tables,modes=MODES,comparisons=COMPARISONS)
        describe(phase,traces,tables)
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
