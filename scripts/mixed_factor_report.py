"""Paired 2 x 2 experiment. Savings are positive for shorter time, in microseconds."""
import argparse
from collections import defaultdict
from math import isfinite
from pathlib import Path
from random import Random
import re
from statistics import median, quantiles

from mixed_factor_run import BLOCKS, JOBS, MODES, PER_BLOCK, PHASES, PLAIN, REPEATS, design
from mixed_hybrid_report import expect, read, write
from mixed_wave_report import check_gate

SUMMARY = "phase mode jobs solves median_ms p90_ms max_error".split()
EFFECTS = "phase metric effect saved_us low_us high_us pct low_pct high_pct".split()
CHECKS = "phase metric effect block1_us block2_us block3_us omit_min_us omit_max_us".split()
METRICS = ("median", "p90")
DRAWS = 3000


def load(source, phase):
    folder = source/phase
    env = (folder/"environment.txt").read_text()
    signatures = re.findall(r"^mixed_hybrid_bench SHA256 ([a-f0-9]{64})$",env,re.M)
    for marker in ("CPUs [0, 2, 4, 6, 8, 10, 12, 14]", "OMP_WAIT_POLICY=ACTIVE",
                   "8 warmup steps, 96 timed steps; reset from the same seed",
                   f"4x2 DRNR 256, K=16, plain only, {phase}, {REPEATS} trials per mode per job"):
        if marker not in env or len(signatures)!=1:
            raise ValueError(f"unexpected configuration: {folder}")
    jobs = read(folder/"jobs.csv",JOBS)
    trials = read(folder/"records.csv",PLAIN)
    if len(trials)!=len(jobs)*len(MODES)*REPEATS:
        raise ValueError("incorrect solve count")
    it = iter(trials)
    times = []
    errors = dict.fromkeys(MODES,0.)
    for (job,block,seq),meta in zip(design(phase),jobs,strict=True):
        expect(meta,job=job,block=block)
        check_gate(meta)
        by_mode = {m:[] for m in MODES}
        total = 0.
        for slot,m in enumerate(seq,1):
            r = next(it)
            expect(r,job=job,slot=slot,mode=m)
            errors[m] = max(errors[m],r["max_current"],r["max_previous"])
            if not 0<r["advance_s"]<=r["total_s"] or errors[m]>1e-12:
                raise ValueError(f"invalid timing or serial mismatch {job}/{slot}")
            by_mode[m].append(r["advance_s"]*1e6)
            total += r["total_s"]
        if not isfinite(total) or total>meta["job_s"]+1e-6:
            raise ValueError("impossible elapsed time")
        times.append(tuple(by_mode[m] for m in MODES))
    return signatures[0],times,errors


def stats(values):
    """Quantile at (n-1)*p, linear interpolation. Input times in us."""
    ordered = sorted(values)
    return median(ordered),quantiles(ordered,n=10,method="inclusive")[-1]


def cells(times, ids):
    return [stats(t for job in ids for t in times[job][m]) for m in range(len(MODES))]


def contrasts(ref, base, cut, face, both):
    # First argument is original direct, outside the factorial. Each main
    # effect averages the corresponding two simple effects, hence allocates
    # half of the interaction to that factor. Never add interaction again.
    a, b = base-cut, base-face
    ab, ba = face-both, cut-both
    return dict(cut=a,face=b,both=base-both,interaction=ab-a,
                cut_after_face=ab,face_after_cut=ba,main_cut=(a+ab)/2,main_face=(b+ba)/2,
                wide_vs_direct=ref-base,tuned_vs_direct=ref-both)


def evaluate(times,ids):
    # Use the same resampled jobs to compute all quantiles, contrasts and
    # denominators. Reference-only rows use direct as their denominator.
    q = cells(times,ids)
    for metric,values in zip(METRICS,zip(*q,strict=True),strict=True):
        for key,saved in contrasts(*values).items():
            denom = values[0] if key.endswith("_vs_direct") else values[1]
            yield (metric,key),(saved,100*saved/denom)


def ci(draws):
    bounds = quantiles(draws,n=40,method="inclusive")
    return bounds[0],bounds[-1]


def analyze(phase,times,errors,tables,*,modes=MODES,estimator=evaluate):
    """Resample whole five-way jobs, keeping the same draws across all contrasts."""
    ids = range(len(times))
    estimates = dict(estimator(times,ids))
    for m,(p50,p90) in zip(modes,cells(times,ids),strict=True):
        tables["summary"].append([phase,m,len(ids),len(ids)*REPEATS,p50/1000,p90/1000,errors[m]])
    blocks = [range(i*PER_BLOCK,(i+1)*PER_BLOCK) for i in range(BLOCKS)]
    individual = [dict(estimator(times,g)) for g in blocks]
    omitted = [dict(estimator(times,[i for i in ids if i not in g])) for g in blocks]
    samples = defaultdict(list)
    rng = Random(8401+PHASES.index(phase))
    for _ in range(DRAWS):
        group = [rng.choice(g) for g in blocks for _ in g]
        for key,trial in estimator(times,group):
            samples[key].append(trial)
    for key,(saved,pct) in estimates.items():
        us,percent = zip(*samples[key])
        tables["effects"].append([phase,*key,saved,*ci(us),pct,*ci(percent)])
        leave_out = [v[key][0] for v in omitted]
        tables["blocks"].append([phase,*key,*(v[key][0] for v in individual),
                                 min(leave_out),max(leave_out)])


def report(source,output):
    tables = defaultdict(list)
    signatures = set()
    for phase in PHASES:
        sig,times,errors = load(source,phase)
        signatures.add(sig)
        analyze(phase,times,errors,tables)
    if len(signatures)!=1:
        raise ValueError("different binaries across phases")
    output.mkdir(parents=True,exist_ok=True)
    for name,header in (("summary",SUMMARY),("effects",EFFECTS),("blocks",CHECKS)):
        write(output/(name+".csv"),header,tables[name])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    report(args.source,args.out)
