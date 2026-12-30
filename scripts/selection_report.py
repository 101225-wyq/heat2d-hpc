"""Audit each selection and distinguish end-to-end timing from collective diagnostics."""
import argparse
import csv
from pathlib import Path
from statistics import median

from adaptive_report import read, transfer
from balance_report import compare, save
from selection_run import KEY, MODES, TIME, TRACE, schedule

POLICIES = MODES[1:]
SUMMARY = KEY + [m+"_ms" for m in MODES] + (
    "legacy_wins combined_wins legacy_us adaptive_us legacy_switch adaptive_switch boundaries "
    "expanded_us expanded_switch").split()
EFFECTS = KEY + "control candidate ratio_of_medians paired_ratio min_ratio max_ratio wins".split()
COSTS = KEY + ("mode decisions prefix_steps reductions regions switches boundaries fixed_steps "
               "reduction_us").split()
PAIRS = [("legacy", "adaptive"), ("combined", "adaptive"), ("expanded", "adaptive"),
         ("legacy", "expanded"), ("combined", "legacy"), ("combined", "expanded")]


def working_set(nx, ny, ranks, team):
    max_rows = (ny+ranks-1)//ranks
    return 16*(nx+2)*((max_rows+team-1)//team)


def check_epoch(reader, trial, index, length, previous, collective):
    phase, _, nx, ny, _, ranks, team, _, _, mode = trial
    if not (length >= 64 and ranks > 1 and team > 1 and ny//ranks >= 4*team):
        for rank in range(ranks):
            if any(read(reader, (*trial, index, rank, length), len(TRACE))):
                raise ValueError("nonzero fallback record")
        return (0, (0,)*ranks), (0, 0, 0, 1, 0)
    v2 = mode in ("adaptive", "v2", "steps")
    starting = previous is None or previous[0] == 4
    shifts, fixed = [], []
    for rank in range(ranks):
        row = read(reader, (*trial, index, rank, length), len(TRACE))
        prefix, choice, shift, mpi, primary, worker = row[:6]
        scores, pairs, calls, elapsed = row[6:11], row[11:15], row[15], row[16]
        if rank and shared != (prefix, choice, scores, pairs, calls):
            raise ValueError("inconsistent collective decision")
        shared = (prefix, choice, scores, pairs, calls)
        if (phase == "time") != (elapsed == 0):
            raise ValueError("wrong reduction timing pass")
        collective[rank] += elapsed
        n = ny//ranks + (rank < ny % ranks)
        q = (n+team-1)//team
        fixed.append(q//16)
        if v2 and not starting:
            if any((mpi, primary, worker)) or shift != previous[1][rank]:
                raise ValueError("lost incumbent row split")
        else:
            if min(mpi, primary, worker) <= 0:
                raise ValueError("missing probe times")
            expected = transfer(n, team, mpi, primary, worker)
            if shift != (min(expected, q//8) if v2 else expected):
                raise ValueError("incorrect row proposal")
        shifts.append(int(shift))

    reverse = 2**20 < working_set(nx, ny, ranks, team) <= 4*2**20
    if v2:
        a, b = 4, (3 if reverse else 2)
        if not starting:
            a, b = b, a
        if any(scores) or min(pairs) <= 0 or calls != 1 or prefix != (12 if starting else 8):
            raise ValueError("invalid paired trials or collective budget")
        switch = pairs[1] < .95*pairs[0] and pairs[2] < .95*pairs[3]
        if choice != (b if switch else a):
            raise ValueError("invalid paired decision")
        regions = 6 if starting else 5
    else:
        expanded = mode == "expanded"
        mask = [True, True, any(shifts), reverse, expanded]
        width = 2*max(1, length//192) if reverse or expanded else min(5, max(1, length//96))
        if any(pairs) or mask != [v > 0 for v in scores]:
            raise ValueError("invalid candidate list")
        if calls != 1+3*sum(mask) or prefix != 6+3*sum(mask)*width:
            raise ValueError("invalid collective or trial count")
        best = min((s, i) for i, s in enumerate(scores) if s > 0)[1]
        if choice != (best if scores[best] < .97*scores[0] else 0):
            raise ValueError("invalid median decision")
        regions = 3+3*sum(mask)
    actual = fixed if choice == 4 else (shifts if choice in (2, 3) else [0]*ranks)
    state = int(choice), tuple(actual)
    return state, (1, int(prefix), int(calls), regions, int(choice == 4)*(length-int(prefix)))


def check_solve(reader, trial, seconds, minimum=64):
    left, ranks, team = trial[4:7]
    viable = ranks > 1 and team > 1 and trial[3]//ranks >= 4*team
    collective = [0.0]*ranks
    totals = [0]*5
    index = switches = 0
    previous = None
    while left:
        index += 1
        length = 512 if viable and left >= 512+minimum else left
        state, counts = check_epoch(reader, trial, index, length, previous, collective)
        switches += previous is not None and state != previous
        totals = [a+b for a, b in zip(totals, counts)]
        previous = state
        left -= length
    if max(collective) > seconds:
        raise ValueError("collective time exceeds wall time")
    return (*totals[:4], switches, index-1, totals[4], max(collective)*1e6)


def read_campaign(directory, schedule, modes, check, *, trace_first=False):
    """Replay a balanced four-way comparison, optionally tracing every policy."""
    policies = modes if trace_first else modes[1:]
    runs, accum = {}, {}
    with (directory/"timings.csv").open(newline="") as f, (directory/"decisions.csv").open(newline="") as g:
        wall, trace = csv.reader(f), csv.reader(g)
        if next(wall, []) != TIME or next(trace, []) != TRACE:
            raise ValueError("wrong header")
        for phase, *job in schedule():
            key = tuple(job)
            if phase == "time":
                runs[key] = {m: [] for m in modes}
            for rep in range(1, 9 if phase == "time" else 5):
                for pos in range(1, 5):
                    reverse = job[0] == "B"
                    slot = (0, 1, 3, 2)[4-pos if reverse else pos-1]
                    mode = modes[(slot+rep+reverse) % 4]
                    trial = (phase, *key, rep, pos, mode)
                    seconds, current, previous = read(wall, trial, len(TIME))
                    if seconds <= 0 or max(current, previous) > 1e-12:
                        raise ValueError("invalid time or numerical difference")
                    if phase == "time":
                        runs[key][mode].append(seconds)
                    if mode in policies:
                        record = check(trace, trial, seconds)
                        accum.setdefault((key, phase, mode), []).append(record)
        if next(wall, None) is not None or next(trace, None) is not None:
            raise ValueError("extra data")
    return runs, accum


def summarize_campaign(directory, schedule, modes, pairs, check, extra):
    runs, accum = read_campaign(directory, schedule, modes, check)
    policies = modes[1:]
    summary, effects, costs = [], [], []
    for key, times in runs.items():
        stats = {}
        for mode in policies:
            counts = [sum(x) for x in zip(*accum[key, "time", mode])][:-1]
            us = median(r[-1] for r in accum[key, "diagnose", mode])
            stats[mode] = (*counts, us)
            costs.append((*key, mode, *stats[mode]))
        for a,b in pairs:
            effects.append((*key, a, b, *compare(times[a], times[b])))
        summary.append((*key, *(median(times[m])*1000 for m in modes), *extra(key, times, stats)))
    return summary, effects, costs


def summarize(directory):
    def extra(key, times, stats):
        legacy, expanded, new = (stats[m] for m in POLICIES)
        wins = [compare(times[k], times["adaptive"])[-1] for k in ("legacy", "combined")]
        return (*wins, legacy[-1], new[-1], legacy[4], new[4], new[5], expanded[-1], expanded[4])

    return summarize_campaign(directory, schedule, MODES, PAIRS, check_solve, extra)


def describe_active(summary, effects, costs):
    """Count repetitions within a configuration, without pooling absolute times."""
    active = {r[:6] for r in costs if r[7] > 0}
    lines = [f"Active groups {len(active)}, matched rounds {8*len(active)}"]
    for a, b in PAIRS:
        rows = [r for r in effects if r[:6] in active and r[6:8] == (a, b)]
        faster = sum(r[8] > 1 for r in rows)
        lines.append(f"{b} vs {a}   wins {sum(r[-1] for r in rows)}   lower medians {faster}")
    for mode in POLICIES:
        rows = [r for r in costs if r[:6] in active and r[6] == mode]
        values = [sum(r[i] for r in rows) for i in range(7,14)]
        lines.append(mode+"   "+"   ".join(f"{k}={v}" for k,v in zip(COSTS[7:14],values)))
    saved = [1-r[13]/r[12] for r in summary if r[:6] in active]
    lines.append(f"Median reduction time saving across groups {median(saved):.2%}")
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    summary, effects, costs = summarize(args.directory)
    args.output.mkdir(parents=True, exist_ok=True)
    save(args.output/"summary.csv", SUMMARY, summary)
    save(args.output/"effects.csv", EFFECTS, effects)
    save(args.output/"costs.csv", COSTS, costs)
    print(f"Verified {len(summary)} groups, {len(effects)} contrasts, {len(costs)} cost summaries")
    print(describe_active(summary, effects, costs))
