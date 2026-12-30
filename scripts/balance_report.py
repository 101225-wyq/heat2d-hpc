"""Audit the raw traces before computing paired schedule and thread contrasts."""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean, median

from balance_run import KEY, FIELDS, MODES, schedule

ORDER = (0, 1, 7, 2, 6, 3, 5, 4)
PAIRS = [("baseline", "local"), ("local", "linear"), ("linear", "split"),
         ("split", "overlap"), ("baseline", "overlap"),
         ("overlap", "alternating"), ("overlap", "weighted"), ("overlap", "combined"),
         ("weighted", "combined"), ("alternating", "combined"),
         ("baseline", "weighted"), ("baseline", "combined")]
SUMMARY = KEY + ("mode median_ms min_ms max_ms primary_rows worker_rows mpi_us primary_work_us "
                 "worker_work_us primary_end_us worker_end_us end_gap_us ready_us "
                 "cycles_per_update instr_per_update ref_per_k miss_per_k max_diff").split()
CONFIRM = KEY + "mode median_ms min_ms max_ms max_diff".split()
EFFECTS = KEY + "control candidate ratio_of_medians paired_ratio min_ratio max_ratio wins".split()


def row_count(mode, n, team, tid):
    if tid < 0:
        return n
    if mode in ("baseline", "local", "linear"):
        return n//team + int(tid < n % team)
    primary = (n+team-1)//team
    if mode in ("weighted", "combined") and team > 1:
        primary -= primary//16
    primary = min(n, max(primary, 2))
    if tid == 0:
        return primary
    rest, extra = divmod(n-primary, team-1)
    return rest + int(tid <= extra)


def read_run(reader, key, rep, pos, profile, counters):
    batch, nx, ny, steps, ranks, team = key
    slot = ORDER[pos-1 if batch == "A" else 8-pos]
    mode = MODES[(slot+rep+(0 if batch == "A" else 3))%8]
    rows = []
    for rank in range(ranks):
        n = ny//ranks + (rank < ny%ranks)
        for tid in (range(team) if profile else [-1]):
            raw = next(reader, [])
            meta = (*key, rep, pos, mode, rank, tid, row_count(mode,n,team,tid))
            if len(raw) != len(KEY+FIELDS) or raw[:12] != list(map(str,meta)):
                raise ValueError(f"missing or mismatched trial: {meta}")
            values = list(map(float,raw[12:]))
            elapsed, mx, mpi, ready, work, finish, on, run, cyc, ins, refs, miss, diff = values
            if not all(math.isfinite(v) and v >= 0 for v in values) or elapsed <= 0 or diff > 1e-12:
                raise ValueError(f"invalid timing or numerical difference: {meta}")
            if profile:
                if (mpi+ready+work+finish > elapsed+1e-6 or work<=0 or finish<=0 or
                        (tid==0) != (mpi>0) or (mode in MODES[:4]) != (ready>0)):
                    raise ValueError(f"invalid per-thread timing: {meta}")
                if tid and rows[-1][0] != elapsed:
                    raise ValueError("rank wall time differs across threads")
            elif any((mpi,ready,work,finish)):
                raise ValueError("timed run contains instrumentation")
            if profile and counters:
                if (on<=0 or on!=run or not cyc or not ins or
                        not all(v.is_integer() and v < 2**53 for v in values[6:12])):
                    raise ValueError(f"incomplete counter group: {meta}")
            elif any(values[6:12]):
                raise ValueError("unexpected counter data")
            rows.append(values)
    slowest = max(v[0] for v in rows)
    if any(v[1]!=slowest or v[-1]!=rows[0][-1] for v in rows):
        raise ValueError("invalid rank reduction")
    result = [slowest, rows[0][-1]]
    if profile:
        masters = rows[::team]
        others = [v for k,v in enumerate(rows) if k%team]
        # A positive gap means workers spent longer at the step-end barrier.
        primary_end, worker_end = mean(v[5] for v in masters), mean(v[5] for v in others)
        seconds = [mean(v[2] for v in masters), mean(v[4] for v in masters),
                   mean(v[4] for v in others), primary_end, worker_end,
                   worker_end-primary_end, mean(v[3] for v in rows)]
        result.extend(s*1e6/steps for s in seconds)
        if counters:
            result.extend(sum(v[k] for v in rows)*scale/(nx*ny*steps)
                          for k,scale in [(8,1),(9,1),(10,1000),(11,1000)])
    return mode, result


def load_file(path, profile=False, counters=False, *, confirm=False):
    with path.open(newline="") as f:
        reader = csv.reader(f)
        if next(reader,None) != KEY+FIELDS:
            raise ValueError("wrong header")
        table = {}
        for key in schedule(confirm):
            trials = {k: [] for k in MODES}
            for rep in range(1, 6 if profile else 9):
                for pos in range(1,9):
                    mode, result = read_run(reader,key,rep,pos,profile,counters)
                    trials[mode].append(result)
            table[key] = trials
        if next(reader,None) is not None:
            raise ValueError("extra records")
        return table


def compare(a,b):
    ratios = [x/y for x,y in zip(a,b,strict=True)]
    return median(a)/median(b), median(ratios), min(ratios), max(ratios), sum(x>1 for x in ratios)


def contrasts(key, times):
    return [(*key, a, b, *compare(times[a], times[b])) for a, b in PAIRS]


def confirmation(directory):
    summary, extra = [], []
    for key, runs in load_file(directory / "confirm.csv", confirm=True).items():
        times = {mode: [v[0] for v in rows] for mode, rows in runs.items()}
        for mode, tt in times.items():
            summary.append((*key, mode, median(tt)*1000, min(tt)*1000, max(tt)*1000,
                            max(v[1] for v in runs[mode])))
        extra.extend(contrasts(key, times))
    return summary, extra


def summarize(directory):
    info = (directory / "environment.txt").read_text().splitlines()
    flags = [s.split(";")[0] for s in info if s.startswith("counters=")]
    if flags not in (["counters=True"], ["counters=False"]):
        raise ValueError("missing counter setting")
    counters = flags == ["counters=True"]
    wall = load_file(directory / "timings.csv")
    profile = load_file(directory / "threads.csv",True,counters)
    summary, effects = [], []
    for key, runs in wall.items():
        _,_,ny,_,ranks,team = key
        times = {mode:[v[0] for v in rows] for mode,rows in runs.items()}
        for mode, tt in times.items():
            phase = profile[key][mode]
            metrics = [median(v[k] for v in phase) for k in range(2,len(phase[0]))]
            if not counters:
                metrics += [""]*4
            primary = mean(row_count(mode,ny//ranks+(rank<ny%ranks),team,0) for rank in range(ranks))
            summary.append((*key,mode,median(tt)*1000,min(tt)*1000,max(tt)*1000,
                            primary,(ny/ranks-primary)/(team-1),*metrics,
                            max(v[1] for v in runs[mode]+phase)))
        effects.extend(contrasts(key, times))
    return summary,effects


def save(path, header, rows):
    with path.open("w", newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow([f"{x:.10g}" if isinstance(x,float) else x for x in row])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--confirm", action="store_true", help="also verify the longer runs")
    args = parser.parse_args()
    summary,effects = summarize(args.directory)
    args.output.mkdir(exist_ok=True, parents=True)
    if args.confirm:
        longer, extra = confirmation(args.directory)
        effects.extend(extra)
        save(args.output/"confirm_summary.csv", CONFIRM, longer)
        print(f"Verified {len(longer)} longer runs (medians)")
    save(args.output/"summary.csv",SUMMARY,summary)
    save(args.output/"effects.csv",EFFECTS,effects)
    print(f"Verified {len(summary)} summaries, {len(effects)} contrasts")
