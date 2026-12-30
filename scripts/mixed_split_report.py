"""Replay the split experiment. Positive differences are time saved, in us per solve."""
import argparse
from collections import defaultdict
from math import isfinite
from pathlib import Path
from random import Random
import re
from statistics import fmean

from mixed_factor_report import DRAWS, METRICS, SUMMARY, ci, stats
from mixed_hybrid_report import expect, read, write
from mixed_split_run import (BLOCKS, GRID, INCUMBENT, JOBS, MODES, PHASES, PLAIN, ROWS,
                             choose, config, marker, plan)
from mixed_wave_report import check_gate

BASES = (GRID[0],INCUMBENT,"direct-tuned","direct-balance")
POLL = "mode rank steps calls done extra_sweeps current previous".split()
HEADERS = dict(summary=SUMMARY,
               selection="mode median_ratio p90_ratio worst_ratio selected".split(),
               savings=("phase metric mode baseline saved_us low_us high_us pct "
                        "low_pct high_pct block1_pct block2_pct").split(),
               axes="phase metric contrast saved_us low_us high_us".split())


def verify_poll(path):
    # Only the legacy tuned primary on rank zero has a second checkpoint.
    rows = read(path,POLL)
    if len(rows)!=len(MODES)*4:
        raise ValueError("incomplete PMPI audit")
    for i,m in enumerate((*MODES[9:],*GRID)):
        for rank,r in enumerate(rows[i*4:i*4+4]):
            expect(r,mode=m,rank=rank,steps=96)
            extra = r["extra_sweeps"]
            targets = (1+(rank in (1,2)))*96
            if (extra>96 or (extra and not (m=="direct-tuned" and rank==0))
                    or r["calls"]!=targets+extra or r["done"]>targets
                    or max(r["current"],r["previous"])>1e-12):
                raise ValueError("wrong PMPI budget or fields")


def load(root,phase):
    folder = root/phase
    modes,visits = config(phase)
    env = (folder/"environment.txt").read_text()
    hashes = re.findall(r"^SHA256 ([0-9a-f]{64})$",env,re.M)
    for tag in (marker(phase),"CPUs [0, 2, 4, 6, 8, 10, 12, 14]",
                "mpirun --bind-to none; per-worker sched_setaffinity; OMP_WAIT_POLICY=ACTIVE",
                "8 warmup steps, 96 timed steps; reset from the same seed",
                "CMAKE_BUILD_TYPE:STRING=Release","HEAT2D_OPENMP:BOOL=ON","HEAT2D_MPI:BOOL=ON"):
        if not any(line.startswith(tag) for line in env.splitlines()) or len(hashes)!=1:
            raise ValueError("unexpected binary or configuration")
    jobs = read(folder/"jobs.csv",JOBS)
    rows = iter(read(folder/"records.csv",PLAIN))
    errors = dict.fromkeys(modes,0.)
    times = {m:[] for m in modes}
    for (job,b,seq),meta in zip(plan(phase),jobs,strict=True):
        expect(meta,job=job,block=b)
        check_gate(meta)
        for m in modes:
            times[m].append([])
        total = 0.
        for slot,m in enumerate(seq,1):
            r = next(rows,None)
            if not r:
                raise ValueError("missing solve")
            expect(r,job=job,slot=slot,mode=m)
            errors[m] = max(errors[m],r["max_current"],r["max_previous"])
            if errors[m]>1e-12 or not 0<r["advance_s"]<=r["total_s"]:
                raise ValueError("bad time or field error")
            times[m][-1].append(r["advance_s"])
            total += r["total_s"]
        if not isfinite(total) or total>meta["job_s"]+1e-6 or any(len(t[-1])!=visits for t in times.values()):
            raise ValueError("invalid job duration or visit count")
    if next(rows,None) is not None:
        raise ValueError("unexpected trials")
    return hashes[0],times,errors


def pooled(times,ids):
    return {m:stats(t for j in ids for t in jobs[j]) for m,jobs in times.items()}


def verify_choice(times,locked):
    raw = {m:[t for job in jobs for t in job] for m,jobs in times.items()}
    if locked!=choose(raw):
        raise ValueError("choice must be determined from screen only")
    base = stats(raw[INCUMBENT])
    for m in GRID:
        ratios = [x/y for x,y in zip(stats(raw[m]),base)]
        yield [m,*ratios,max(ratios),int(m==locked)]


def contrasts(q):
    """q maps modes to a common quantile, in us. Average over the OTHER axis."""
    def cell(i,o):
        return q[f"direct-i{i}-o{o}"]
    for k in ROWS[1:]:
        yield f"inner_{k}_vs_0",fmean(cell(0,o)-cell(k,o) for o in ROWS)
        yield f"outer_{k}_vs_0",fmean(cell(i,0)-cell(i,k) for i in ROWS)
    for i in ROWS[1:]:
        for o in ROWS[1:]:
            yield f"interaction_i{i}_o{o}",cell(i,0)+cell(0,o)-cell(i,o)-cell(0,0)


def compare(phase,times,table):
    # Each draw resamples whole independent MPI jobs within each block;
    # use exactly the same IDs for all cells, quantiles and denominators.
    width = 2*len(MODES)
    blocks = [range(k*width,(k+1)*width) for k in range(BLOCKS)]
    rng = Random(8801+PHASES.index(phase))
    point = pooled(times,range(width*BLOCKS))
    per_block = [pooled(times,g) for g in blocks]
    changes,axes = defaultdict(list),defaultdict(list)
    for _ in range(DRAWS):
        ids = [rng.choice(g) for g in blocks for _ in g]
        draw = pooled(times,ids)
        for k,metric in enumerate(METRICS):
            q = {m:t[k]*1e6 for m,t in draw.items()}
            for m in GRID:
                for ref in BASES:
                    if m!=ref:
                        delta = q[ref]-q[m]
                        changes[metric,m,ref].append((delta,100*delta/q[ref]))
            for name,delta in contrasts(q):
                axes[metric,name].append(delta)
    for k,metric in enumerate(METRICS):
        for m in GRID:
            for ref in BASES:
                if m==ref:
                    continue
                saved = point[ref][k]-point[m][k]
                us,pct = zip(*changes[metric,m,ref])
                by_block = [100*(1-g[m][k]/g[ref][k]) for g in per_block]
                table["savings"].append([phase,metric,m,ref,saved*1e6,*ci(us),
                                         100*saved/point[ref][k],*ci(pct),*by_block])
        for name,delta in contrasts({m:t[k]*1e6 for m,t in point.items()}):
            table["axes"].append([phase,metric,name,delta,*ci(axes[metric,name])])


def report(root,out):
    verify_poll(root/"poll.csv")
    table = defaultdict(list)
    locked = (root/"choice.txt").read_text().strip()
    signatures = set()
    for phase in PHASES:
        signature,times,errors = load(root,phase)
        signatures.add(signature)
        if len(signatures)!=1:
            raise ValueError("different binaries across phases")
        modes,visits = config(phase)
        n = len(modes)*2*BLOCKS
        for m,(mid,p90) in pooled(times,range(n)).items():
            table["summary"].append([phase,m,n,n*visits,mid*1000,p90*1000,errors[m]])
        if phase=="screen":
            table["selection"].extend(verify_choice(times,locked))
        else:
            compare(phase,times,table)
    out.mkdir(exist_ok=True,parents=True)
    for name,header in HEADERS.items():
        write(out/(name+".csv"),header,table[name])
    if out.resolve()!=root.resolve():
        (out/"choice.txt").write_text(locked+"\n")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    report(args.source,args.out)
