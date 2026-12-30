"""Audit complete four-way jobs and estimate sensitivity to removing a whole batch."""
import argparse
import csv
from pathlib import Path
from statistics import median, quantiles

from balance_report import save
from cadence_run import FOCUS, HEADER, LAYOUTS, PAIRED, STAGES, order
from jitter_report import check_load
from stability_run import mad
from wave_report import p90

STATS = "n p10_ms median_ms p90_ms mad_ratio over120".split()


def collect(root, stage, layout):
    folder = root/stage/layout/"raw"
    jobs = list(order(stage,layout))
    loads = check_load(folder,layout,[("time",key,*FOCUS) for key,_ in jobs])
    groups = {mode: [] for mode in STAGES[stage]}
    with (folder/"timings.csv").open(newline="") as f:
        rows = csv.reader(f)
        if next(rows,[]) != HEADER:
            raise ValueError("invalid timing header")
        for (key,mode),load in zip(jobs,loads,strict=True):
            block = []
            for rep in range(1,9):
                r = next(rows,[])
                if len(r)!=len(HEADER) or r[:2]!=[key,str(rep)]:
                    raise ValueError("missing or misplaced solve")
                t,a,b = map(float,r[2:])
                if not (0<t<load["duration"] and 0<=a<=1e-12 and 0<=b<=1e-12):
                    raise ValueError("invalid timing or serial comparison")
                block.append(1000*t)
            if sum(block) >= 1000*load["duration"]:
                raise ValueError("timings exceed job duration")
            groups[mode].append(block)
        if next(rows,None) is not None:
            raise ValueError("extra solve")
    return groups


def stats(t):
    return (len(t),quantiles(t,n=10,method="inclusive")[0],median(t),p90(t),
            mad(t),sum(x>120 for x in t))


def flatten(blocks, skip=None):
    return [t for i,block in enumerate(blocks) if i!=skip for t in block]


def effects(base, blocks):
    # Independent processes. Match by the four-way batch, never by inner repetition.
    for metric in (median,p90):
        def change(skip=None):
            return 100*(metric(flatten(blocks,skip))/metric(flatten(base,skip))-1)
        loo = [change(i) for i in range(len(base))]
        wins = sum(metric(b)<metric(a) for a,b in zip(base,blocks,strict=True))
        yield from (change(),wins,min(loo),max(loo))


def paired_rows(root, layout):
    """Match all four modes within one repetition and enforce the rotation."""
    folder = root/"paired"/layout/"raw"
    loads = check_load(folder,layout,[("time",letter,*FOCUS) for letter in PAIRED])
    modes = STAGES["confirm"]
    groups = {mode: [] for mode in modes}
    for batch,(letter,load) in enumerate(zip(PAIRED,loads,strict=True),1):
        reverse = letter=="B"
        pattern = [2,3,1,0] if reverse else [0,1,3,2]
        with (folder/f"{batch}{letter}.csv").open(newline="") as f:
            rows = csv.reader(f)
            for rep in range(1,9):
                for pos,code in enumerate(pattern,1):
                    mode = modes[(code+rep+int(reverse))%4]
                    r = next(rows,[])
                    if len(r)!=7 or r[:4]!=["time",str(rep),str(pos),mode]:
                        raise ValueError("incomplete paired rotation")
                    t,a,b = map(float,r[4:])
                    if not (0<t<load["duration"] and 0<=a<=1e-12 and 0<=b<=1e-12):
                        raise ValueError("invalid paired time or field")
                    groups[mode].append(1000*t)
            if next(rows,None) is not None:
                raise ValueError("trailing paired data")
            if sum(sum(t[-8:]) for t in groups.values()) >= 1000*load["duration"]:
                raise ValueError("paired times exceed job duration")
    return groups


def report(root, out):
    summary, batches, comparison = [], [], []
    for stage in STAGES:
        for layout in LAYOUTS if stage=="confirm" else LAYOUTS[:1]:
            groups = collect(root,stage,layout)
            for mode,blocks in groups.items():
                key = (stage,layout,mode)
                summary.append((*key,*stats(flatten(blocks))))
                for i,block in enumerate(blocks,1):
                    batches.append((*key,i,*stats(block)))
                if mode!="periodic":
                    comparison.append((*key,len(blocks),*effects(groups["periodic"],blocks)))
                _,low,med,tail,_,over = summary[-1][3:]
                print(*key,f"P10={low:.2f} median={med:.2f} P90={tail:.2f} over120={over}")
    paired = []
    for layout in LAYOUTS:
        groups = paired_rows(root,layout)
        for mode,t in groups.items():
            base = groups["periodic"]
            change = [100*(y/x-1) for x,y in zip(base,t,strict=True)]
            paired.append((layout,mode,*stats(t),median(change),sum(x<0 for x in change),
                           100*(median(t)/median(base)-1),100*(p90(t)/p90(base)-1)))
    out.mkdir(parents=True,exist_ok=True)
    save(out/"paired.csv",["layout","mode"]+STATS+["paired_delta_pct","paired_wins",
                                                  "median_delta_pct","p90_delta_pct"],paired)
    key = ["stage","layout","mode"]
    save(out/"summary.csv",key+STATS,summary)
    save(out/"batches.csv",key+["batch"]+STATS,batches)
    changes = [m+"_"+k for m in ("median","p90") for k in
               ("delta_pct","wins","loo_min_pct","loo_max_pct")]
    save(out/"relative.csv",key+["batches"]+changes,comparison)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("output",type=Path)
    a = p.parse_args()
    report(a.directory,a.output)
