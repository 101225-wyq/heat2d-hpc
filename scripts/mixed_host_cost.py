"""Independent host-probe overhead check. Same uninstrumented direct executable."""
import argparse
from contextlib import nullcontext
import csv
from pathlib import Path
import time

from mixed_host_run import collect
from mixed_hybrid_report import expect, read, write
from mixed_irq_run import CPUS, idle_window, launch, prepare
from mixed_wave_report import check_gate, paired, timing

KEY = "pair position enabled job".split()
JOBS = KEY+"attempt mean_busy peak_busy job_s bytes_added".split()
DATA = KEY+"slot advance_s total_s max_current max_previous".split()
SUMMARY = "enabled pairs solves median_ms p90_ms wins median_pct median_lo median_hi p90_pct p90_lo p90_hi".split()
NAME = "DRNR:direct:16:plain"


def blocks():
    for i in range(8):
        first = int(i%4 in (1,2))
        yield i+1, 1, first
        yield i+1, 2, 1-first


def run(build, dst):
    binary = prepare(build, dst, list(CPUS))
    env = dst/"environment.txt"
    env.write_text(env.read_text().replace(", 96 independent diagnostic steps","")
                   + "N=256 DRNR K16, no guest probes. Windows PDH on/off, interval 5 ms.\n")
    with ((dst/"jobs.csv").open("x",newline="") as jf,
          (dst/"records.csv").open("x",newline="") as df):
        jobs, data = (csv.writer(f,lineterminator="\n") for f in (jf,df))
        jobs.writerow(JOBS)
        data.writerow(DATA)
        for pair,pos,enabled in blocks():
            with (collect(5) if enabled else nullcontext()) as probe:
                time.sleep(.5)
                for job in (1,2):
                    key = [pair,pos,enabled,job]
                    gate = idle_window(CPUS)
                    before = probe[1].stat().st_size if probe else 0
                    lines,elapsed = launch(binary,CPUS,4,0,[(256,NAME)]*12)
                    after = probe[1].stat().st_size if probe else 0
                    if probe and (probe[0].poll() is not None or after<=before):
                        raise RuntimeError("missing host activity")
                    jobs.writerow([*key,*gate,elapsed,after-before])
                    for slot,row in zip(range(1,13),lines,strict=True):
                        if (len(row)!=6 or row[:2]!=["plain",NAME]
                                or not all(0<=float(x)<=1e-12 for x in row[-2:])):
                            raise ValueError("incorrect two-layer result")
                        data.writerow([*key,slot,*row[2:]])
                    df.flush()
                    jf.flush()
            print(pair,pos,enabled,flush=True)


def report(src, out):
    jobs = iter(read(src/"jobs.csv",JOBS))
    data = iter(read(src/"records.csv",DATA))
    groups = [[],[]]
    for pair,pos,enabled in blocks():
        for job in (1,2):
            key = dict(zip(KEY,[pair,pos,enabled,job]))
            meta = next(jobs)
            expect(meta,**key)
            check_gate(meta)
            if bool(meta["bytes_added"])!=bool(enabled):
                raise ValueError("bad host activity")
            total = 0.
            for slot in range(1,13):
                r = next(data)
                expect(r,**key,slot=slot)
                if not 0<r["advance_s"]<=r["total_s"] or max(r[k] for k in DATA[-2:])>1e-12:
                    raise ValueError("invalid plain record")
                total += r["total_s"]
                groups[enabled].append(r)
            if total>meta["job_s"]+1e-6:
                raise ValueError("invalid job time")
    if next(jobs,None) or next(data,None):
        raise ValueError("extra record")
    wins,effects = paired(groups[1],groups[0])
    out.mkdir(parents=True,exist_ok=True)
    write(out/"host-cost.csv", SUMMARY, [
        [0,8,len(groups[0]),*timing(groups[0]),0,*([0]*6)],
        [1,8,len(groups[1]),*timing(groups[1]),wins,*(x for v in effects for x in (v[1],v[4],v[5]))]])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--build",type=Path,help="collect new runs before replay")
    args = parser.parse_args()
    if args.build:
        run(args.build,args.root/"cost")
    report(args.root/"cost",args.root)
