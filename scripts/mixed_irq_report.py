"""Offline replay. Report observation windows, never impute a precise VM pause."""
import argparse
from bisect import bisect_left, bisect_right
from collections import deque, defaultdict, namedtuple
import csv
import gzip
import lzma
from math import isfinite
from pathlib import Path
from statistics import median, quantiles

from mixed_cpu_report import classify, fetch, key_of, reference, worker
from mixed_hybrid_report import expect, read, write
from mixed_host_run import CLOCK, PINS
from mixed_irq_run import CPUS, FIELDS, JOBS, LOGS, MODES, OBSERVED, PLAIN, design
from mixed_wave_report import check_gate, paired, timing

COLUMNS = ("sample before_ns after_ns vp wait dispatches guest elapsed hypervisor "
           "migrations external virtual").split()
Host = namedtuple("Host", COLUMNS)
Point = namedtuple("Point", "x start stop ref delta kind cpu utc irq host wider")
PERF = ("phase baseline mode jobs solves median_ms p90_ms wins median_pct median_lo "
        "median_hi p90_pct p90_lo p90_hi max_error").split()
OVER = ("phase mode level solves median_ms p90_ms median_pct p90_pct setup_us finish_us").split()
TIME = "phase guest_ns trips best_rtt_ns offset_low_ns offset_high_ns".split()
MAPPING = "cpu dominant_vp thread_ms own_pct next_pct".split()
LIMIT = 500_000  # ns padding beyond the two adjacent offset bounds


def performance(source, phase):
    jobs = read(source/"jobs.csv", JOBS)
    data = read(source/"records.csv", PLAIN)
    groups = defaultdict(list)
    it = iter(data)
    for (job, offset, seq), meta in zip(design(phase), jobs, strict=True):
        expect(meta, job=job, profile_first=offset)
        check_gate(meta)
        total = 0.
        for slot, mode in enumerate(seq, 1):
            v = next(it, {})
            expect(v, job=job, slot=slot, mode=mode)
            if not 0<v["advance_s"]<=v["total_s"] or max(v[k] for k in PLAIN[-2:])>1e-12:
                raise ValueError("invalid solver timing or serial difference")
            total += v["total_s"]
            groups[mode].append(dict(v, pair=job))
        if total > meta["job_s"]+1e-6:
            raise ValueError("impossible job duration")
    if next(it, None) is not None:
        raise ValueError("extra untraced records")
    for i, mode in enumerate(MODES):
        rows = groups[mode]
        for baseline in MODES[:max(1,i)]:
            wins, effects = paired(rows, groups[baseline])
            yield [phase, baseline, mode, len(jobs), len(rows), *timing(rows), wins,
                   *(x for v in effects for x in (v[1], v[4], v[5])),
                   max(v[k] for v in rows for k in PLAIN[-2:])]


def stream(folder, name, header):
    path = folder/name
    if name.endswith(".gz"):
        archive = path.with_suffix(".xz")
        if archive.is_file() == path.is_file():
            raise ValueError(f"expected one archive for {name}")
        file = lzma.open(archive, "rt", newline="") if archive.is_file() else gzip.open(path,"rt",newline="")
    else:
        file = path.open(newline="")
    with file:
        rows = csv.reader(file, strict=True)
        if next(rows, None)!=header:
            raise ValueError(f"bad header for {name}")
        yield from rows


def calibrate(root, phases):
    it = stream(root, "sync.csv", CLOCK)
    labels = ["begin", "pins"]
    for phase in phases:
        labels.append(phase)
        labels.extend(f"{phase}-{j}" for j,_,_ in design(phase))
    last = 0
    for phase in [*labels, "end"]:
        stamps = [tuple(map(int, fetch(it, [phase], 4))) for _ in range(25)]
        for a,t,b in stamps:
            if a<last or b<=a or t<=0:
                raise ValueError("invalid clock observations")
            last = b
        # Discard no constraint from a fast round trip. A long first trip
        # includes process startup. Limit clock drift within each burst by
        # retaining only the last 10 ms of round trips with both endpoints.
        ref = stamps[-1][2]
        burst = [(a,t,b) for a,t,b in stamps if ref-a<=10_000_000]
        if len(burst)<3:
            raise ValueError(f"too few fast clock observations at {phase}")
        lo = max(t-b for a,t,b in burst)
        hi = min(t-a for a,t,b in burst)
        if not 0<=hi-lo<=2*LIMIT:
            raise ValueError(f"failed host clock calibration {phase}: {lo} .. {hi}")
        yield [phase, ref, len(burst), min(b-a for a,t,b in burst), lo, hi]
    if next(it, None) is not None:
        raise ValueError("extra clock calibration")


def clock_bounds(anchors, utc):
    # No assumption that Windows and guest UTC are equal. Use both outer
    # bounds around each job and allow another 0.5 ms on either side.
    stamps, intervals = anchors
    i = bisect_right(stamps,utc)
    if not 0<i<len(stamps):
        raise ValueError("UTC outside clock calibration")
    prev, after = intervals[i-1:i+1]
    low = min(prev[0],after[0])
    high = max(prev[1],after[1])
    if high-low>max(2_000_000, (stamps[i]-stamps[i-1])//100):
        raise ValueError("clock jump near solve")
    return (low+high)//2, (high-low+1)//2+LIMIT


def host_data(root):
    data = {cpu: [] for cpu in CPUS}
    last = 0
    for i,row in enumerate(stream(root,"host.csv.gz",COLUMNS)):
        if len(row)!=len(COLUMNS):
            raise ValueError("incomplete host row")
        v = Host(*map(int, row))
        if (v.sample!=i//8+1 or v.vp!=CPUS[i%8] or v.before_ns>v.after_ns or min(v)<0
                or (i%8 and (v.before_ns,v.after_ns)!=batch)
                or (not i%8 and v.before_ns<=last)):
            raise ValueError("invalid host order or timestamps")
        values = data[v.vp]
        if values and any(a>b for a,b in zip(values[-1][4:],v[4:])):
            raise ValueError("host counter reset")
        values.append(v)
        batch = v.before_ns,v.after_ns
        last = v.after_ns
    if not data[0] or len({len(rows) for rows in data.values()})!=1:
        raise ValueError("missing host data")
    return data, [r.before_ns for r in data[0]], [r.after_ns for r in data[0]]


def mapping(root, host, anchors):
    data, before, after = host
    for cpu, row in zip(CPUS, read(root/"pins.csv", PINS), strict=True):
        expect(row, cpu=cpu)
        shift, pad = clock_bounds(anchors, row["start_ns"])
        i = bisect_left(before,row["start_ns"]+shift+pad+10_000_000)
        j = bisect_right(after,row["end_ns"]+shift-pad-10_000_000)-1
        if j<=i or not 300_000_000<=row["thread_ns"]<=1.02*(row["end_ns"]-row["start_ns"]):
            raise ValueError("insufficient single-CPU calibration")
        if any(r[j].elapsed<=r[i].elapsed for r in data.values()):
            raise ValueError("stale calibration base")
        rates = {vp:100*(r[j].guest-r[i].guest)/(r[j].elapsed-r[i].elapsed) for vp,r in data.items()}
        if max(rates,key=rates.get)!=cpu or rates[cpu]<75:
            raise ValueError(f"unconfirmed guest CPU to VP mapping: {rates}")
        yield [cpu, cpu, row["thread_ns"]/1e6, rates[cpu], sorted(rates.values())[-2]]


def host_window(host, cpu, start, end, pad=LIMIT):
    rows, before, after = host
    i = bisect_right(after,start-pad)-1
    j = bisect_left(before,end+pad)
    if i<0 or j>=len(before):
        raise ValueError("uncovered solve")
    # A repeated PDH base can indicate a stale update. Expand out past
    # repeated values rather than treating a zero delta as evidence.
    values = rows[cpu]
    while i>0 and values[i].elapsed==values[i-1].elapsed:
        i -= 1
    while j<len(values)-1 and values[j].elapsed==values[j-1].elapsed:
        j += 1
    a,b = values[i], values[j]
    if b.elapsed<=a.elapsed or b.elapsed==values[j-1].elapsed:
        raise ValueError("stale PDH base")
    return (a.sample, b.sample, b.after_ns-a.before_ns,
            *(y-x for x,y in zip(a[4:], b[4:], strict=True)))


def irq_window(rows, index, start, end):
    # Conservative outer bracket. Even reading a single /proc file takes
    # time, so snapshots intersecting the row loop cannot serve as endpoints.
    a = next((v for v in reversed(rows) if v[2]<=start), None)
    b = next((v for v in rows if v[0]>=end), None)
    if a is None or b is None:
        raise ValueError("unbounded interrupt observation")
    p = 3+index*len(FIELDS)
    return (b[2]-a[0], *(b[k]-a[k] for k in range(p,p+len(FIELDS))))


def take_irq(it, key):
    rows = []
    while it and it[0][:4]==key:
        r = tuple(map(int,it.popleft()[4:]))
        if (len(r)!=3+8*len(FIELDS) or min(r)<0 or not 0<r[0]<=r[1]<=r[2] or
                (rows and (r[0]<rows[-1][2] or any(x<y for x,y in zip(r[3:],rows[-1][3:]))))):
            raise ValueError("invalid interrupt snapshot")
        rows.append(r)
    if len(rows)<2:
        raise ValueError("missing IRQ bracket")
    return rows


def check_anchor(times, earlier, low, high):
    a,utc,b,c = times
    if (not 0<a<=b<c or b-a>LIMIT or not low<utc<high or
            earlier and (earlier[1]>=utc or earlier[3]>=a)):
        raise ValueError("bad clock anchor, job or order")


def diagnostics(root, phase, host, tables, clocks):
    source = root/phase
    logs = {k: stream(source, k, h) for k,h in LOGS.items()}
    jobs, trials, workers, blocks, switches, anchors, irq = logs.values()
    irq = deque(irq)
    cases, spans = defaultdict(list), defaultdict(list)
    count = errors = 0
    for job, offset, seq in design(phase):
        attempt, mean, peak, elapsed = map(float,fetch(jobs,[str(job),str(offset)],6))
        if not all(isfinite(v) and v>=0 for v in (attempt,mean,peak,elapsed)):
            raise ValueError("invalid timing or gate")
        check_gate(dict(attempt=attempt, mean_busy=mean, peak_busy=peak))
        total = 0.
        earlier = None
        ix = next(i for i,row in enumerate(tables["clock"]) if row[0]==f"{phase}-{job}")
        low,high = clocks[0][ix:ix+2]
        for slot, (mode,level) in enumerate(seq,1):
            key = [str(job), str(slot), mode, level]
            durations = list(map(float,fetch(trials,key,9)))
            setup, t, finish, current, previous = durations
            if not all(isfinite(v) and v>=0 for v in durations) or t==0 or max(current,previous)>1e-12:
                raise ValueError("invalid timing or difference")
            count += 1
            errors = max(errors,current,previous)
            total += sum(durations[:3])
            cases[mode,level].append(dict(advance_s=t, setup=setup, finish=finish))
            if level!="off":
                a,utc,b,c = map(int,fetch(anchors,key,8))
                check_anchor((a,utc,b,c), earlier, low, high)
                earlier = (a,utc,b,c)
                shift, pad = clock_bounds(clocks, utc)
                origin = utc+shift-(a+b)//2
                snapshots = take_irq(irq,key) if level!="thin" else []
            for i,cpu in enumerate(CPUS):
                ident = key+[str(i//2),str(i%2)]
                times = []
                samples, _ = worker(blocks,switches,ident,fetch(workers,ident,9),
                                    job,slot,offset,"off" if level=="off" else "sparse",
                                    t,stride=16,timestamps=times)
                for x,(start,stop) in zip(samples,times,strict=True):
                    if start<a-t*1e9-1000 or stop>c+t*1e9+1000:
                        raise ValueError("segment outside run")
                    guest = irq_window(snapshots,i,start,stop) if snapshots else ()
                    hv = host_window(host,cpu,origin+start,origin+stop,pad+(b-a+1)//2)
                    wider = host_window(host,cpu,origin+start,origin+stop,pad+(b-a+1)//2+5_000_000)
                    spans[mode,level].append((x,start,stop,cpu,origin+start,guest,hv,wider))
        if total>elapsed+1e-6:
            raise ValueError("bad elapsed time")
    if irq or any(next(it,None) is not None for it in logs.values()):
        raise ValueError("trailing records")
    tables["checks"].append([phase,count,errors])
    for (mode,level), rows in cases.items():
        if level!="pulse":
            t,q = timing(rows)
            u,v = timing(cases[mode,"off"])
            tables["overhead"].append([phase,mode,level,len(rows),t,q,100*(t/u-1),100*(q/v-1),
                *(1e6*median(r[k] for r in rows) for k in ("setup","finish"))])
        if level=="off":
            continue
        groups = defaultdict(list)
        data = spans[mode,level]
        for x,*_ in data:
            if level!="pulse" or not pulse(x):
                groups[key_of(x)].append(x)
        refs = {k:reference(g) for k,g in groups.items()}
        points = []
        for x,start,stop,cpu,utc,guest,hv,wider in data:
            ref = refs[key_of(x)]
            kind,_ = classify(x,ref)
            points.append(Point(x,start,stop,ref,x.wall-ref.wall,kind,cpu,utc,guest,hv,wider))
        if level=="pulse":
            controls = [p for p in points if pulse(p.x)]
            if (len(controls)!=8 or any(p.kind!=pulse(p.x) or p.delta<20000 for p in controls)):
                raise ValueError("missing or incorrectly detected positive control")
            tables["controls"].extend(detail(phase,mode,level,p) for p in controls)
        else:
            summarize(tables,phase,mode,level,points)


def pulse(x):
    if (x.rank,x.thread,x.step,x.begin)==(0,1,32,33):
        return "cycles"
    if (x.rank,x.thread,x.step,x.begin)==(3,0,64,1):
        return "paused"
    return None


ID = ["phase","mode","level"]
EVENT = ID+"job slot cpu step begin end host_est_ns wall cpu_time margin cycles ins off preempt valid".split()
EVENT += "ref_wall ref_cpu ref_cycles ref_ins excess kind irq_window_ns".split()+FIELDS
EVENT += ["first_sample","last_sample","host_window_ns"]+COLUMNS[4:]
STATS = ID+("threshold_us n bad_pmu spikes paused cycles gap uncertain switched "
            "unchanged_instructions zero_irq zero_hard zero_dispatch zero_wait zero_both").split()
MATCH = ID+("group pairs irq_window_us nonzero_irq nonzero_hvs nonzero_hyp nonzero_soft "
            "host_window_us dispatched migrated wait_raw dispatches guest_pct").split()


def detail(phase,mode,level,p):
    x = p.x
    return [phase,mode,level,x.job,x.slot,p.cpu,x.step,x.begin,x.end,p.utc,
            *x[7:],*p.ref,p.delta,p.kind,*(p.irq or [""]*8),*p.host]


def summarize(tables,phase,mode,level,points):
    ident = [phase,mode,level]
    matched = defaultdict(list)
    for p in points:
        if p.x.wall<2*p.ref.wall and p.x.valid:
            matched[p.x.job,p.x.step,key_of(p.x)].append(p)
    for limit in (10,20,50):
        hits = [p for p in points if p.delta>=max(limit*1000,p.ref.wall)]
        tables["spikes"].append(ident+[limit,len(points),sum(not p.x.valid for p in points),len(hits),
            *(sum(p.kind==k for p in hits) for k in ("paused","cycles","gap","uncertain")),
            sum(p.x.off>0 for p in hits),
            sum(abs(p.x.ins-p.ref.ins)<=.01*p.ref.ins for p in hits if p.kind=="gap"),
            sum(not any(p.irq[1:]) for p in hits) if level=="watch" else "",
            sum(not any(p.irq[1:6]) for p in hits) if level=="watch" else "",
            sum(p.host[4]==0 for p in hits),sum(p.host[3]==0 for p in hits),
            sum(not any(p.irq[1:]) and not p.host[4] for p in hits) if level=="watch" else ""])
    hits = [p for p in points if p.delta>=max(20000,p.ref.wall)]
    tables["events"].extend(detail(*ident,p) for p in hits)
    pairs, used = [], set()
    for p in hits:
        if p.kind!="gap":
            continue
        # Same job, step, mode, worker and exact row range; disjoint PDH intervals.
        options = [q for q in matched[p.x.job,p.x.step,key_of(p.x)]
                   if (q.wider[1]<p.wider[0] or p.wider[1]<q.wider[0]) and q.x not in used]
        if options:
            q = min(options,key=lambda q:abs(p.utc-q.utc))
            pairs.append((p,q))
            used.add(q.x)
            tables["pairs"].append(ident+[p.x.job,p.x.slot,q.x.slot,p.cpu,p.x.step,p.x.begin,p.x.end,
                *[value for s in (p,q) for value in (*s.host,*s.wider,*(s.irq or [""]*8))]])
    for group,rows in zip(("gap","ordinary"),zip(*pairs)):
        active = level=="watch"
        elapsed = sum(p.host[6] for p in rows)
        tables["matched"].append(ident+[group,len(rows),
            median(p.irq[0] for p in rows)/1000 if active else "",
            *(sum(any(p.irq[a:b]) for p in rows) if active else "" for a,b in ((1,8),(1,2),(2,3),(6,8))),
            median(p.host[2] for p in rows)/1000,
            sum(p.host[4]>0 for p in rows),sum(p.host[8]>0 for p in rows),
            sum(p.host[3] for p in rows),sum(p.host[4] for p in rows),
            100*sum(p.host[5] for p in rows)/elapsed if elapsed else ""])
        for scale in ("host","wider"):
            obs = [getattr(p,scale) for p in rows]
            tot = lambda k: sum(v[k] for v in obs)
            tables["sensitivity"].append(ident+[group,scale,len(obs),median(v[2] for v in obs)/1000,
                100*tot(5)/tot(6),tot(3)/tot(4) if tot(4) else "",
                sum(v[5]>v[6] for v in obs),sum(v[4]==0 for v in obs)])


PAIR = ID+"job gap_slot ordinary_slot cpu step begin end".split()+[
    f"{kind}_{col}" for kind in ("gap","ordinary")
    for col in (EVENT[-11:]+["wide_"+name for name in EVENT[-11:]]+["irq_window_ns"]+FIELDS)]
SENSITIVITY = ID+"group window pairs median_us guest_pct raw_wait_per_dispatch guest_over_base no_dispatch".split()
QUALITY = ("cpu readings median_query_us p90_query_us median_interval_us p90_interval_us "
           "repeated_base guest_over_base wait_without_dispatch").split()


def quality(host):
    for cpu,v in host[0].items():
        query = [r.after_ns-r.before_ns for r in v]
        gaps = [b.before_ns-a.before_ns for a,b in zip(v,v[1:])]
        if not gaps:
            raise ValueError("host sample too short")
        repeated = excess = unmatched = 0
        for a,b in zip(v,v[1:]):
            repeated += b.elapsed==a.elapsed
            excess += b.guest-a.guest>b.elapsed-a.elapsed
            unmatched += b.dispatches==a.dispatches and b.wait>a.wait
        yield [cpu,len(v),*(x/1000 for g in (query,gaps)
              for x in (median(g),quantiles(g,n=10,method="inclusive")[-1])),repeated,excess,unmatched]


TREND = ["first_sample","last_sample","cpu","ms","guest_pct","dispatches","migrations","raw_wait"]


def trend(host):
    # Adjacent disjoint intervals of at least a second. This is a coarse
    # health check on the same capture, not an independent 1 Hz collector.
    rows, before, after = host
    i = 0
    while i<len(before):
        j = bisect_left(before,after[i]+1_000_000_000)
        if j>=len(before):
            break
        for cpu,series in rows.items():
            a,b = series[i],series[j]
            if b.elapsed<=a.elapsed:
                raise ValueError("stale trend counters")
            yield [a.sample,b.sample,cpu,(before[j]-before[i])/1e6,
                   100*(b.guest-a.guest)/(b.elapsed-a.elapsed),
                   b.dispatches-a.dispatches,b.migrations-a.migrations,b.wait-a.wait]
        i = j


def report(root, dest, pilot=False):
    phases = ("control",) if pilot else ("control","profile","replica")
    headers = dict(clock=TIME, mapping=MAPPING, checks=["phase","solves","max_diff"],
                   controls=EVENT, spikes=STATS, events=EVENT, overhead=OVER, matched=MATCH,
                   performance=PERF, pairs=PAIR, trend=TREND, quality=QUALITY, sensitivity=SENSITIVITY)
    tables = defaultdict(list)
    tables["clock"] = list(calibrate(root,phases))
    host = host_data(root)
    tables["quality"] = list(quality(host))
    tables["trend"] = list(trend(host))
    clocks = ([r[1] for r in tables["clock"]], [r[-2:] for r in tables["clock"]])
    tables["mapping"] = list(mapping(root,host,clocks))
    for phase in phases:
        diagnostics(root,phase,host,tables,clocks)
    if not pilot:
        for phase in ("first","repeat"):
            tables["performance"].extend(performance(root/phase,phase))
    dest.mkdir(parents=True,exist_ok=True)
    for name,header in headers.items():
        if any(len(r)!=len(header) for r in tables[name]):
            raise ValueError(f"bad table {name}")
        write(dest/(name+".csv"),header,tables[name])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    report(args.source,args.out,args.pilot)
