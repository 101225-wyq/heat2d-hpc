"""Low-background WSL/Linux campaign with explicit placement and all trials retained."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median
import time

from budget_local import MODES, check_local
from hybrid import launch, topology
from selection_report import read_campaign
from selection_run import collect

FOCUS = (2048, 2048, 96, 4, 2)
PLACEMENTS = ("front", "back", "spread")
ORDER = (("front", "back", "spread"), ("spread", "back", "front"),
         ("back", "front", "spread"), ("spread", "front", "back"))
LOAD = ("layout cpus batch nx ny steps ranks threads attempts pre_busy pre_max "
        "other_busy cpu_stall swap_pages started duration").split()


def placement(name):
    groups = topology()
    if len(groups) < 16:
        raise ValueError("need 16 visible cores for placement controls")
    ids = {"front": range(8), "back": range(8,16), "spread": range(1,16,2)}
    return [groups[i][0] for i in ids[name]]


def sample():
    cpu = {}
    for line in Path("/proc/stat").read_text().splitlines():
        key, *ticks = line.split()
        if key.startswith("cpu") and key[3:].isdigit():
            vals = list(map(int, ticks[:8]))
            total = sum(vals)
            cpu[int(key[3:])] = (total-vals[3]-vals[4], total)
    stall = int(Path("/proc/pressure/cpu").read_text().splitlines()[0].split("total=")[1])
    swap = sum(int(l.split()[1]) for l in Path("/proc/vmstat").read_text().splitlines()
               if l.startswith(("pswpin ", "pswpout ")))
    return cpu, stall, swap, time.monotonic()


def busy(a, b, cores):
    return [(b[0][c][0]-a[0][c][0])/max(1,b[0][c][1]-a[0][c][1]) for c in cores]


def guarded(layout, folder, reorder=None):
    def timed(_, ranks, team, cmd):
        cpus = placement(layout)[:ranks*team]
        if reorder is not None:
            mapped = reorder(cpus,cmd[5])
            if sorted(mapped)!=sorted(cpus):
                raise ValueError("changed CPU set")
            cpus = mapped
        for attempt in range(1, 61):
            a = sample()
            time.sleep(.5)
            b = sample()
            load = busy(a,b,cpus)
            mean = sum(load)/len(load)
            if mean <= .05 and max(load) <= .25 and b[2] == a[2]:
                break
        else:
            raise RuntimeError("no quiet start in 30s, keep partial evidence")
        started = time.time()
        result = launch(cpus, ranks, team, cmd)
        c = sample()
        others = busy(b,c,b[0].keys()-set(cpus))
        elapsed = c[3]-b[3]
        path = folder/"load.csv"
        header = not path.exists()
        with path.open("a", newline="") as f:
            out = csv.writer(f,lineterminator="\n")
            if header:
                out.writerow(LOAD)
            out.writerow([layout, "|".join(map(str,cpus)),cmd[5], *cmd[1:4], ranks, team,
                          attempt,mean,max(load),sum(others)/len(others),
                          (c[1]-b[1])/1e6/elapsed,c[2]-b[2],started,elapsed])
        return result
    return timed


def capture(build, folder, power, layout, jobs, prefix, metrics=None):
    # Never mix two builds inside one experiment.
    stamp = (build/"hybrid_adaptive").stat()
    signature = f"{stamp.st_ino},{stamp.st_size},{stamp.st_mtime_ns}"
    lock = folder.parent/"binary.txt"
    if lock.exists() and lock.read_text().strip() != signature:
        raise RuntimeError("binary changed between batches")
    lock.write_text(signature+"\n")
    collect(build, folder, power, jobs, prefix,
            "Per mode, 1 warmup then 8 timed or 4 diagnostic rounds. CPU order above is the default. "
            "Actual CPUs and quiet-start samples in load.csv.", guarded(layout, folder), metrics)
    if (build/"hybrid_adaptive").stat().st_mtime_ns != stamp.st_mtime_ns:
        raise RuntimeError("binary changed during capture")


def screen_jobs(i):
    return [("time", "AB"[i%2], *FOCUS)]


def screen(build, root, power):
    root.mkdir(parents=True, exist_ok=False)
    (root/"topology.json").write_text(json.dumps(topology())+"\n")
    for i, layouts in enumerate(ORDER):
        for layout in layouts:
            print(i+1, layout, flush=True)
            capture(build, root/f"{i+1}-{layout}", power, layout, lambda: screen_jobs(i),
                    "local-")


def mad(times):
    m = median(times)
    return median(abs(t/m-1) for t in times)


def scores(root):
    # Only the duplicate fixed kernels participate in placement selection.
    for layout in PLACEMENTS:
        gaps, times = [], []
        for i in range(len(ORDER)):
            runs, _ = read_campaign(root/f"{i+1}-{layout}", lambda: screen_jobs(i), MODES, check_local)
            r = next(iter(runs.values()))
            a, b = r["combined"], r["adaptive"]
            gaps.extend(abs(x/y-1) for x,y in zip(a,b,strict=True))
            times.extend(a+b)
        yield layout, median(gaps), mad(times), median(times)*1000


def best(root):
    return min(scores(root), key=lambda r: (r[1]+r[2], r[3]))[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--build", type=Path)
    parser.add_argument("--power", default="unrecorded")
    args = parser.parse_args()
    if args.build:
        from simd_run import output
        output("cmake","--build",args.build,"--target","hybrid_adaptive")
        screen(args.build, args.directory, args.power)
    for row in scores(args.directory):
        print(*row)
    print("selected", best(args.directory))
