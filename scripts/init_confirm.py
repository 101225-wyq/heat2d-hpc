"""Independent paired check against the uninstrumented H53 initializer."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median
import subprocess
from tempfile import TemporaryDirectory

from balance_report import save
from batch_report import p90, read_job
from batch_run import CASES, NX, NY, busy, environment, measure, placement, quiet_start, sample
from init_report import check_group, unpack

MODES = ("original","factor")


def schedule():
    for block, order in enumerate("ABBA"*4, 1):
        for slot, mode in enumerate(MODES if order=="A" else MODES[::-1],1):
            yield block,slot,mode


def capture(directory, old, new, power):
    directory.mkdir(parents=True,exist_ok=False)
    cpus = placement("front")
    (directory/"cpus.json").write_text(json.dumps(cpus)+"\n")
    commands, stamps = {}, {}
    for mode,build in zip(MODES,(old,new),strict=True):
        if "CMAKE_BUILD_TYPE:STRING=Release" not in (build/"CMakeCache.txt").read_text().splitlines():
            raise ValueError("expected two Release builds")
        binary = build/"hybrid_batch"
        commands[mode] = binary
        stamps[mode] = binary.stat().st_mtime_ns
        info = environment(build,binary,power).replace(str(build.resolve().parent),".")
        (directory/(mode+".txt")).write_text(info)
    if commands["original"].samefile(commands["factor"]):
        raise ValueError("use the old and new binaries from separate builds")
    with TemporaryDirectory(dir=new) as tmp, (directory/"raw.csv").open("x",newline="") as stream:
        args = [str(NX),str(NY),Path(tmp)/"refs"]
        subprocess.run([commands["original"],*args,"reference"],check=True)
        writer = csv.writer(stream,lineterminator="\n")
        for block,slot,mode in schedule():
            attempt,mean,peak,before = quiet_start(cpus)
            binary = commands[mode]
            option = None if mode=="original" else mode
            rows,elapsed = measure(cpus,[binary,*args],CASES,option)
            after = sample()
            other = busy(before,after,before[0].keys()-set(cpus))
            writer.writerow(["group",block,slot,mode,attempt,mean,peak,sum(other)/len(other),
                             after[2]-before[2]])
            writer.writerows(rows)
            stream.flush()
            if binary.stat().st_mtime_ns!=stamps[mode]:
                raise ValueError("binary changed during paired check")
            print(block,slot,mode,round(elapsed,2),"ms",flush=True)


def report(directory, out):
    cpus = json.loads((directory/"cpus.json").read_text())
    if len(cpus)!=8 or len(set(cpus))!=8 or any(type(c)!=int or c<0 for c in cpus):
        raise ValueError("invalid CPU list")
    data = {m:[] for m in MODES}
    previous = 0
    with (directory/"raw.csv").open(newline="") as stream:
        rows = csv.reader(stream)
        for block,slot,mode in schedule():
            key = (block,slot,mode)
            if mode=="original":
                check_group(rows,key)
                start,end,ns,_ = read_job(rows,cpus,(block,slot,CASES),1)
                prepare = ns[3]/1e6
            else:
                start,end,q,_ = unpack(rows,key,cpus)
                prepare = q["prepare_ms"]
            if start<=previous:
                raise ValueError("overlapping jobs")
            previous = end
            data[mode].append((slot,(end-start)/1e6,prepare))
        if next(rows,None) is not None:
            raise ValueError("extra records")
    pairs = []
    for block,(old,new) in enumerate(zip(*data.values(),strict=True),1):
        pairs.append([block,"original" if old[0]==1 else "factor",old[1],new[1],
                      old[1]-new[1],old[1]/new[1],old[2],new[2]])
    out.mkdir(parents=True,exist_ok=True)
    save(out/"pairs.csv", "block first original_ms factor_ms saved_ms speedup "
         "original_prepare_ms factor_prepare_ms".split(), pairs)
    for mode,records in data.items():
        times = [r[1] for r in records]
        print(mode,"median, p90, median prepare (ms)",median(times),p90(times),
              median(r[2] for r in records))
    print("wins",sum(r[4]>0 for r in pairs),"of",len(pairs),
          "median paired speedup",median(r[5] for r in pairs))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--builds",nargs=2,type=Path,metavar=("OLD","NEW"))
    p.add_argument("--power")
    args=p.parse_args()
    if args.builds:
        if not args.power:
            p.error("record --power with --builds")
        capture(args.directory,*args.builds,args.power)
    report(args.directory,args.output)
