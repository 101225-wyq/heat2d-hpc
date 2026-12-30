"""Replay independent row ranges. Match by physical work, not just thread ID."""
import argparse
from collections import Counter, defaultdict, namedtuple
import csv
import gzip
import lzma
from math import isfinite
from pathlib import Path
from statistics import median

from mixed_cpu_run import CPUS, FILES, LEVELS, WIDE, design
from mixed_hybrid_report import write
from mixed_progress_report import timing
from mixed_wave_report import check_gate, untraced

Slice = namedtuple("Slice", "job slot rank thread step begin end wall cpu margin cycles ins off preempt valid")
REF = namedtuple("Ref", "wall cpu cycles ins")
THRESHOLDS = (10, 20, 50)
LEVEL_HEADER = "phase mode level".split()
OVERHEAD = LEVEL_HEADER+"jobs median_ms p90_ms median_pct p90_pct setup_us finish_us".split()
SPIKES = LEVEL_HEADER+("threshold_us segments spikes paused cycles gap uncertain "
                       "cpu_rise any_switch preempted jobs_with_spikes").split()
DETAIL = LEVEL_HEADER+list(Slice._fields)+"ref_wall ref_cpu ref_cycles ref_ins kind".split()
RANGES = LEVEL_HEADER+("rank thread begin end count median_wall_ns median_cpu_ns median_cycles "
                       "median_instructions with_switch bad_pmu").split()
SCHEDULE = LEVEL_HEADER+"switches preemptions in_compute preemptions_in_compute outside_compute".split()


def table(src, file):
    path = src/file
    if file.endswith(".gz"):
        # Campaigns use fast streaming gzip between jobs. Ship the same
        # CSV under XZ to keep the offline replay archive small.
        packed = path.with_suffix(".xz")
        if packed.exists() and path.exists():
            raise ValueError("ambiguous slice archive")
        source = lzma.open(packed, "rt", newline="") if packed.exists() else gzip.open(path, "rt", newline="")
    else:
        source = path.open(newline="")
    with source as stream:
        rows = csv.reader(stream, strict=True)
        header = FILES[file]
        if next(rows, None) != header:
            raise ValueError(f"bad {file} header")
        yield from rows


def fetch(it, key, size):
    row = next(it, [])
    if len(row) != size or row[:len(key)] != key:
        raise ValueError(f"expected {key}, got {row[:6]}")
    return row[len(key):]


def ranges(rank, thread, pieces):
    # Local row intervals [begin,end). Chunks end at MPI_Test, which can
    # stop polling early, leaving 17 rather than 16 + 1 rows on rank 0.
    if thread:
        return pieces == [[32+(rank==0), 63+(rank==3 or rank==0)]]
    if rank:
        return pieces == [[1, 17], [17, 32]]
    return pieces in ([[0, 16], [16, 33]], [[0, 16], [16, 32], [32, 33]])


def worker(blocks, switches, key, params, job, slot, offset, level, duration, *, stride=8, timestamps=None):
    rank, thread = map(int, key[4:6])
    cpu, n, m = map(int, params)
    if cpu != CPUS[rank*2+thread] or not 0 <= n <= 288 or not 0 <= m < 1024:
        raise ValueError("invalid pin or count")
    hw = level in ("all", "sparse", "control")
    clock = hw or level == "cpu"
    if not clock and m:
        raise ValueError("unexpected switch data")
    pairs = []
    for _ in range(m):
        x, y, preempt = map(int, fetch(switches, key, 9))
        if (x <= 0 or y < x or preempt not in (0, 1) or (pairs and pairs[-1][1] > x)):
            raise ValueError("bad switch interval")
        pairs.append((x, y, preempt))
    pieces = defaultdict(list)
    last = 0
    samples = []
    seen = set()
    for _ in range(n):
        s, begin, end, t0, start, stop, t1, c, cyc, ins, en, run = map(int, fetch(blocks, key, 18))
        if not (0 < t0 <= start < stop <= t1 and last <= t0 and min(c, cyc, ins, en, run) >= 0):
            raise ValueError("clock or counter order")
        if not clock and (t0 != start or t1 != stop or c):
            raise ValueError("unexpected CPU data")
        if not hw and (en or run or cyc or ins):
            raise ValueError("unexpected PMU data")
        if not samples:
            origin = t0
        if t1-origin > duration*1e9+1000 or (samples and samples[-1].step > s):
            raise ValueError("time span or step order")
        last = t1
        if timestamps is not None:
            timestamps.append((start, stop))
        pieces[s].append([begin, end])
        away = forced = 0
        for j, (a, b, flag) in enumerate(pairs):
            elapsed = max(0, min(stop, b)-max(start, a))
            if elapsed:
                seen.add(j)
                away += elapsed
                forced += flag
        samples.append(Slice(job, slot, rank, thread, s, begin, end, stop-start, c,
                             start-t0+t1-stop, cyc, ins, away, forced,
                             int(hw and en == run and en > 0 and cyc > 0 and ins > 0)))
    steps = [] if level=="off" else range(1+offset, 97, stride) if level=="sparse" else range(1, 97)
    if list(pieces) != list(steps) or any(not ranges(rank, thread, v) for v in pieces.values()):
        raise ValueError("missing, overlapping or unexpected row ranges")
    return samples, [m, sum(x[2] for x in pairs), len(seen),
                     sum(pairs[j][2] for j in seen), m-len(seen)]


def load(source, phase):
    cases = defaultdict(list)
    segments = defaultdict(list)
    counts = defaultdict(lambda: [0]*5)
    jobs, trials, workers, blocks, switches = (table(source, name) for name in FILES)
    for job, offset, seq in design(phase):
        attempts, mean, peak, elapsed = fetch(jobs, [str(job), str(offset)], 6)
        mean, peak, elapsed = map(float, (mean, peak, elapsed))
        if not all(isfinite(v) and v>=0 for v in (mean, peak, elapsed)):
            raise ValueError("invalid job or gate")
        check_gate(dict(attempt=int(attempts), mean_busy=mean, peak_busy=peak))
        timed = 0
        for slot, (mode, level) in enumerate(seq, 1):
            key = [str(job), str(slot), mode, level]
            durations = list(map(float, fetch(trials, key, 9)))
            setup, advance, finish, current, previous = durations
            if (not all(isfinite(v) and v>=0 for v in durations) or not advance or
                    max(current, previous)>1e-12):
                raise ValueError("bad timing or serial comparison")
            timed += advance
            case = (mode, level)
            cases[case].append(dict(advance_s=advance, setup=setup, finish=finish))
            for i in range(8):
                ident = key+[str(i//2), str(i%2)]
                data, hits = worker(blocks, switches, ident, fetch(workers, ident, 9),
                                    job, slot, offset, level, advance)
                segments[case].extend(data)
                for j, num in enumerate(hits):
                    counts[case][j] += num
        if timed > elapsed+1e-6:
            raise ValueError("impossible job time")
    for it in (jobs, trials, workers, blocks, switches):
        if next(it, None) is not None:
            raise ValueError("unexpected records")
    return cases, segments, counts


def key_of(x):
    return x.rank, x.thread, x.begin, x.end


def reference(group):
    pmu = [x for x in group if x.valid]
    return REF(median(x.wall for x in group), median(x.cpu for x in group),
               median(x.cycles for x in pmu) if pmu else 0,
               median(x.ins for x in pmu) if pmu else 0)


def classify(x, ref):
    # A switch overlapping only the marker reads is NOT charged to compute.
    # Subtract BOTH bracketing intervals before accepting increased CPU time.
    extra = x.wall-ref.wall
    charged = x.cpu-x.margin-ref.cpu >= extra/2
    if x.off >= extra/2:
        return "paused", charged
    if x.off or not charged or not x.valid or not ref.cycles:
        return "uncertain", charged
    if (x.cycles-ref.cycles)*ref.wall >= ref.cycles*extra/2:
        return "cycles", charged
    return "gap", charged


def analyze(root, phase, tables):
    cases, blocks, counts = load(root/phase, phase)
    for (mode, level), runs in cases.items():
        ident = [phase, mode, level]
        t, q = timing(runs)
        bt, bq = timing(cases[mode, "off"])
        tables["overhead"].append(ident+[len(runs), t, q, 100*(t/bt-1), 100*(q/bq-1),
                                        median(r["setup"] for r in runs)*1e6,
                                        median(r["finish"] for r in runs)*1e6])
        tables["schedule"].append(ident+counts[mode, level])
        if level=="off":
            continue
        samples = blocks[mode, level]
        groups = defaultdict(list)
        for x in samples:
            groups[key_of(x)].append(x)
        refs = {key: reference(g) for key, g in groups.items()}
        for key, group in sorted(groups.items()):
            tables["ranges"].append(ident+list(key)+[len(group), *refs[key],
                sum(x.off>0 for x in group),
                sum(not x.valid for x in group) if level in ("all","sparse") else 0])
        flagged = []
        for x in samples:
            ref = refs[key_of(x)]
            extra = x.wall-ref.wall
            if extra < max(10000, ref.wall):
                continue
            kind, charged = classify(x, ref)
            flagged.append((x, extra, kind, charged))
            if extra >= 20000:
                tables["events"].append(ident+list(x)+list(ref)+[kind])
        for limit in THRESHOLDS:
            hit = [(x, k, c) for x, e, k, c in flagged if e>=1000*limit]
            labels = Counter(k for x, k, c in hit)
            tables["spikes"].append(ident+[limit, len(samples), len(hit),
                *(labels[k] for k in ("paused", "cycles", "gap", "uncertain")),
                sum(c for x, k, c in hit), sum(x.off>0 for x, k, c in hit),
                sum(x.preempt>0 for x, k, c in hit), len({x.job for x, k, c in hit})])


def controls(root):
    _, blocks, _ = load(root/"control", "control")
    for (mode, level), samples in blocks.items():
        for rank, thread, step, begin, pulse in ((0, 1, 24, 33, "work"), (3, 0, 64, 1, "sleep")):
            matches = [x for x in samples if (x.rank, x.thread, x.begin)==(rank, thread, begin)]
            ref = reference([x for x in matches if x.step!=step])
            for x in matches:
                if x.step==step:
                    yield ["control", mode, level, *x, *ref, classify(x, ref)[0], pulse]


def report(source, output):
    for phase in ("first", "repeat"):
        untraced(source/phase, output/phase, wide=True)
    headers = dict(overhead=OVERHEAD, schedule=SCHEDULE, ranges=RANGES, spikes=SPIKES, events=DETAIL)
    tables = {name: [] for name in headers}
    for phase in ("profile", "replica"):
        analyze(source, phase, tables)
    for name, header in headers.items():
        write(output/(name+".csv"), header, tables[name])
    write(output/"controls.csv", DETAIL+["pulse"], controls(source))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report(args.source, args.output)
