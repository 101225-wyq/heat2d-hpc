"""Find first in-window primary start spread crossings in 16-step runs."""
import argparse
from collections import defaultdict, namedtuple
from pathlib import Path
from statistics import fmean, median

import mixed_arrival_report as base
from mixed_cut_report import neighbors, overhead
from mixed_hybrid_report import write
from mixed_onset_run import EVENTS, MODES, PHASES, marker, plan, window

THRESHOLDS = (15,20,30)
COMPARISONS = ((1,0),(2,0),(3,0))
# Absolute per-rank durations, then signed differences late minus early.
PARTS = ("irecv first_send second_send rows16 test rest wait_recv cut "
         "wait_send to_gate peer_late release exit gap").split()
KEYS = [p+"_us" for p in PARTS]
HEADERS = {k:base.HEADERS[k] for k in ("summary","savings","overhead")}
HEADERS.update(
    diagnosis=("phase cross inner switched peer_late span_larger median_excess_us "
               "peer_gap_half pending_neighbors_any not_started_any edges missed "
               "waiting median_lower_us next_available closer").split(),
    onsets=("phase mode threshold_us windows left clear cross inner changed_pair "
            "prior_us inherited_us growth_us spread_us dominant post_delta_median_us "
            "switched crossing_pending median_growth_us median_spread_us "
            "peak_growth_us").split()+KEYS,
    crossings=("phase mode job slot offset step early late prior_us inherited_us "
               "growth_us spread_us dominant miss_mask not_started_neighbors "
               "pending_neighbors switched peer_start_lag_us peer_span_us "
               "main_span_us peer_late_abs_us peer_wall_minus_cpu_us "
               "main_wall_minus_cpu_us").split()+KEYS,
    chains=("phase mode job slot step sender receiver send_slot missed not_started "
            "posting_done_missed wait_before_send_us wait_recv_us lag_us next_lag_us").split(),
    windows=("phase mode job slot offset solve_ms group first_us peak_us peak_step "
             "cross_step voluntary involuntary max_wall_minus_cpu_us").split(),
    links=("phase mode sender receiver send_slot samples missed not_started "
           "posting_done_missed ambiguous_missed sender_lag_us wait_recv_us").split(),
    roles=("phase mode rank samples last_pct spread_us to_confirm_us "
           "observed_us main_span_us peer_span_us").split()+KEYS,
    scheduling=("phase mode rank thread windows voluntary involuntary "
                "switched wall_us cpu_us median_wall_minus_cpu_us max_wall_minus_cpu_us").split())

Frame = namedtuple("Frame","step events polls posts")
Run = namedtuple("Run","job slot offset frames counters")
Jump = namedtuple("Jump","step early late prior inherited spread parts")


def sends_down(mode,rank):
    if rank not in (1,2):
        return False
    return mode==MODES[3] or (rank==1 and mode==MODES[1]) or (rank==2 and mode==MODES[2])


def edge(mode,frame,sender,receiver):
    # A send can match before Isend returns. Start and end here are
    # *bounds* on the call, also when a PROC_NULL occupies the first slot.
    is_first = (receiver>sender)==sends_down(mode,sender)
    recv_posted,between,_ = frame.posts[sender]
    lower,upper = ((recv_posted,between) if is_first else
                   (between,frame.events[sender].posted_ns))
    sweep,mask = frame.polls[receiver]
    missed = not bool(mask & (1 if sender>receiver else 2))
    if lower>(frame.events[receiver].received_ns if missed else sweep):
        raise ValueError("confirmation before possible send")
    return (1 if is_first else 2,missed,lower>sweep,missed and upper<=sweep,
            missed and lower<=sweep<upper)


def samples(reader,job,slot,mode,offset,elapsed):
    steps = window(offset)
    more = []
    def records():
        for _ in range(4*len(steps)):
            row = next(reader,[])
            if len(row)!=len(EVENTS):
                raise ValueError("missing onset record")
            more.append(tuple(map(int,row[len(base.EVENTS):])))
            yield row[:len(base.EVENTS)]
    frames = []
    counters = []
    checked = base.frames(records(),job,slot,mode,steps,elapsed)
    for step,(events,polls,_) in zip(steps,checked,strict=True):
        posts = []
        for i,(e,data) in enumerate(zip(events,more[-4:],strict=True)):
            posted,first,pre = data[:3]
            if not e.begin_ns<=posted<=first<=e.posted_ns<=pre<=polls[i][0]:
                raise ValueError("invalid posting or poll sequence")
            posts.append(data[:3])
            if step!=steps[-1]:
                if any(data[3:]):
                    raise ValueError("unexpected intermediate counter")
                continue
            initial = frames[0].events[i]
            spans = (e.leave_ns-initial.begin_ns,e.peer_leave_ns-initial.peer_begin_ns)
            for start,span in zip((3,7),spans):
                wall,cpu,v,n = data[start:start+4]
                if (not 0<span<=wall<=elapsed*1e9+1000 or not 0<cpu<=elapsed*1e9+1000
                        or not 0<=min(v,n)<=max(v,n)<2**63):
                    raise ValueError("invalid thread counter")
                counters.append((wall,cpu,v,n))
        frame = Frame(step,events,polls,posts)
        for rank in range(4):
            for peer in neighbors(rank):
                edge(mode,frame,rank,peer)
        frames.append(frame)
    return Run(job,slot,offset,frames,counters)


def intervals(frame,following,rank):
    e = frame.events[rank]
    posted,first,pre = frame.posts[rank]
    # After main arrival, charge only the extra wait for a later peer.
    # Then follow the local first exit and the primary's own exit.
    times = (e.begin_ns,posted,first,e.posted_ns,pre,frame.polls[rank][0],
             e.ready_ns,e.received_ns,e.edges_ns,e.sent_ns,e.arrive_ns,
             max(e.arrive_ns,e.peer_arrive_ns),min(e.leave_ns,e.peer_leave_ns),
             e.leave_ns,following.events[rank].begin_ns)
    parts = tuple(b-a for a,b in zip(times,times[1:]))
    if min(parts)<0 or len(parts)!=len(PARTS):
        raise ValueError("invalid interval")
    return parts


def starts(frame):
    return [e.begin_ns for e in frame.events]


def spread(frame):
    times = starts(frame)
    return max(times)-min(times)


def jump(prev,cur):
    b = starts(cur)
    f = b.index(min(b))
    r = b.index(max(b))
    a = starts(prev)
    # Preserve the same two ranks when looking back. Previous max-minus-min
    # need not equal the inherited, signed gap between these two ranks.
    inherited = a[r]-a[f]
    diff = tuple(x-y for x,y in zip(intervals(prev,cur,r),intervals(prev,cur,f),strict=True))
    if inherited+sum(diff)!=spread(cur) or cur.step!=prev.step+1:
        raise ValueError("nonconsecutive or inconsistent transition")
    return Jump(cur.step,f,r,spread(prev),inherited,spread(cur),diff)


def crossing(frames,threshold):
    # A window that is already high cannot locate the original onset.
    limit = threshold*1000
    if spread(frames[0])>=limit:
        return "left",None
    for a,b in zip(frames,frames[1:]):
        if spread(b)>=limit:
            return "cross",jump(a,b)
    return "clear",None


def dominant(values):
    return PARTS[max(range(len(PARTS)),key=values.__getitem__)]


def switched(run):
    return any(v or n for _,_,v,n in run.counters)


def episode(mode,run,event):
    # Check both links *out of* the newly late rank in the crossing step.
    # The receiver's sweep may predate even the source's first send.
    frame = run.frames[event.step-run.frames[0].step]
    prev = run.frames[event.step-run.frames[0].step-1]
    late = event.late
    outgoing = [edge(mode,frame,late,p) for p in neighbors(late)]
    live = (late<3)+2*(late>0)
    incoming = live ^ prev.polls[late][1]
    return incoming,sum(e[2] for e in outgoing),sum(e[1] for e in outgoing)


def late_role(run,event):
    # Inspect the *preceding* work of the newly late rank. Window
    # counters cannot localize an interruption to a particular step.
    index = event.step-run.frames[0].step-1
    e = run.frames[index].events[event.late]
    start = e.peer_begin_ns-e.begin_ns
    peer = e.peer_arrive_ns-e.peer_begin_ns
    main = e.arrive_ns-e.begin_ns
    extra = max(0,e.peer_arrive_ns-e.arrive_ns)
    if max(0,start+peer-main)!=extra:
        raise ValueError("inconsistent peer delay")
    def gap(thread):
        wall,cpu,_,_ = run.counters[2*event.late+thread]
        return wall-cpu
    return tuple(x/1000 for x in (start,peer,main,extra,gap(1),gap(0)))


def follow(mode,run,event):
    """Outgoing edges only, from the newly late primary in the crossing step."""
    i = event.step-run.frames[0].step
    frame = run.frames[i]
    src = event.late
    for dst in neighbors(src):
        slot,missed,late,posted,_ = edge(mode,frame,src,dst)
        lower = frame.posts[src][slot-1]
        recv = frame.events[dst]
        # The neighbor cannot finish waiting for this halo before its
        # matching send starts. Attribute no time beyond the lower bound.
        before = max(0,lower-recv.ready_ns)
        wait = recv.received_ns-recv.ready_ns
        if before>wait or (before and not missed):
            raise ValueError("inconsistent neighbor wait")
        lag = frame.events[src].begin_ns-recv.begin_ns
        following = ""
        if i+1<len(run.frames):
            next_frame = run.frames[i+1]
            following = (next_frame.events[src].begin_ns-next_frame.events[dst].begin_ns)/1000
        yield (src,dst,slot,int(missed),int(late),int(posted),before/1000,
               wait/1000,lag/1000,following)


def summarize(phase,mode,runs,tables):
    # Each run contributes at most one first crossing at each threshold.
    for threshold in THRESHOLDS:
        groups = defaultdict(list)
        for elapsed,run in runs:
            label,event = crossing(run.frames,threshold)
            groups[label].append((run,event))
            if threshold!=20:
                continue
            spreads = [spread(f) for f in run.frames]
            tables["windows"].append([phase,mode,run.job,run.slot,run.offset,elapsed*1000,
                label,spreads[0]/1000,max(spreads)/1000,
                run.frames[spreads.index(max(spreads))].step,event.step if event else 0,
                sum(v for _,_,v,_ in run.counters),sum(n for _,_,_,n in run.counters),
                max(wall-cpu for wall,cpu,_,_ in run.counters)/1000])
            if event:
                e = event
                for link in follow(mode,run,e):
                    tables["chains"].append([phase,mode,run.job,run.slot,e.step,*link])
                tables["crossings"].append([phase,mode,run.job,run.slot,run.offset,
                    e.step,e.early,e.late,e.prior/1000,e.inherited/1000,
                    sum(e.parts)/1000,e.spread/1000,dominant(e.parts),
                    *episode(mode,run,e),int(switched(run)),*late_role(run,e),
                    *(x/1000 for x in e.parts)])
        cross = groups["cross"]
        row = [phase,mode,threshold,len(runs),len(groups["left"]),len(groups["clear"]),len(cross)]
        if cross:
            events = [e for _,e in cross]
            avg = base.means([e.parts for e in events],KEYS)
            row.extend([sum(e.late in (1,2) for e in events),
                sum(e.prior!=e.inherited for e in events),
                fmean(e.prior for e in events)/1000,
                fmean(e.inherited for e in events)/1000,
                sum(avg),fmean(e.spread for e in events)/1000,dominant(avg),
                median(sum(e.parts[:3]) for e in events)/1000,
                sum(switched(run) for run,_ in cross),
                sum(episode(mode,run,e)[2]>0 for run,e in cross),
                median(sum(e.parts) for e in events)/1000,
                median(e.spread for e in events)/1000,
                max(sum(e.parts) for e in events)/1000,*avg])
        else:
            row.extend([""]*(len(HEADERS["onsets"])-len(row)))
        tables["onsets"].append(row)


def diagnose(phase,mode,runs,tables):
    if len(runs)!=96:
        raise ValueError("wrong probe count")
    summarize(phase,mode,runs,tables)
    links,roles = defaultdict(list),defaultdict(list)
    for _,run in runs:
        for k,frame in enumerate(run.frames):
            for src,e in enumerate(frame.events):
                for dst in neighbors(src):
                    slot,missed,late,posted,ambiguous = edge(mode,frame,src,dst)
                    receiver = frame.events[dst]
                    links[src,dst,slot].append((missed,late,posted,ambiguous,
                        e.begin_ns-receiver.begin_ns,receiver.received_ns-receiver.ready_ns))
                if k==len(run.frames)-1:
                    continue
                first = min(starts(frame))
                obs = base.observed(src,e,*frame.polls[src])
                roles[src].append((100*(src==starts(frame).index(max(starts(frame)))),
                    spread(frame),obs-e.begin_ns,obs-first,e.arrive_ns-e.begin_ns,
                    e.peer_arrive_ns-e.peer_begin_ns,*intervals(frame,run.frames[k+1],src)))
    for (src,dst,slot),rows in sorted(links.items()):
        miss,late,posted,uncertain,lag,wait = zip(*rows)
        if sum(miss)!=sum(late)+sum(posted)+sum(uncertain):
            raise ValueError("invalid send attribution")
        tables["links"].append([phase,mode,src,dst,slot,len(rows),sum(miss),sum(late),
            sum(posted),sum(uncertain),fmean(lag)/1000,fmean(wait)/1000])
    for rank,rows in roles.items():
        tables["roles"].append([phase,mode,rank,len(rows),
                                *base.means(rows,HEADERS["roles"][4:])])
    for lane in range(8):
        data = [r.counters[lane] for _,r in runs]
        wall,cpu,v,n = zip(*data)
        diff = [(w-c)/1000 for w,c in zip(wall,cpu)]
        tables["scheduling"].append([phase,mode,lane//2,lane%2,len(runs),sum(v),sum(n),
            sum(int(a+b>0) for a,b in zip(v,n)),fmean(wall)/1000,fmean(cpu)/1000,
            median(diff),max(diff)])


def combined(tables):
    # Pooled descriptive counts only. Do not treat overlapping windows
    # across solves as independent jobs for timing inference.
    def rows(name,batch):
        for row in tables[name]:
            if batch=="all" or row[0]==batch:
                yield dict(zip(HEADERS[name],row,strict=True))
    for batch in (*PHASES,"all"):
        events = list(rows("crossings",batch))
        links = list(rows("chains",batch))
        peers = [e for e in events if e["dominant"]=="peer_late"]
        exposed = [e for e in links if e["wait_before_send_us"]>0]
        followup = [e for e in exposed if e["next_lag_us"]!=""]
        excess = [e["peer_span_us"]-e["main_span_us"] for e in peers]
        tables["diagnosis"].append([batch,len(events),sum(e["late"] in (1,2) for e in events),
            sum(e["switched"] for e in events),len(peers),
            sum(d>abs(e["peer_start_lag_us"]) for d,e in zip(excess,peers,strict=True)),
            median(excess) if peers else "",
            sum(e["peer_wall_minus_cpu_us"]>=e["peer_late_abs_us"]/2 for e in peers),
            sum(e["pending_neighbors"]>0 for e in events),
            sum(e["not_started_neighbors"]>0 for e in events),
            len(links),sum(e["missed"] for e in links),len(exposed),
            median(e["wait_before_send_us"] for e in exposed) if exposed else "",
            len(followup),sum(abs(e["next_lag_us"])<abs(e["lag_us"]) for e in followup)])


def report(root,out):
    base.verify_poll(root/"poll.csv",MODES)
    tables = defaultdict(list)
    hashes = set()
    options = dict(modes=MODES,schedule=plan,tag_for=marker,sample_reader=samples,event_fields=EVENTS)
    for phase in PHASES:
        prod,t,err,_,_ = base.load(root,phase,False,**options)
        diag,off,diagnostic_error,on,traces = base.load(root,phase,True,**options)
        hashes.add((prod,diag))
        if prod==diag or len(hashes)!=1:
            raise ValueError("wrong or changed executable")
        base.timing(phase,t,err,tables,modes=MODES,comparisons=COMPARISONS)
        for mode in MODES:
            diagnose(phase,mode,traces[mode],tables)
        overhead(phase,off,on,diagnostic_error,tables,MODES)
    combined(tables)
    out.mkdir(exist_ok=True,parents=True)
    for name,header in HEADERS.items():
        if (not tables[name] and name not in ("chains","crossings")) or any(len(row)!=len(header) for row in tables[name]):
            raise ValueError(f"bad table {name}")
        write(out/(name+".csv"),header,tables[name])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    report(args.root,args.out)
