"""Audit the budget decision independently before comparing matched solves."""
import argparse
from pathlib import Path
from statistics import median

from adaptive_report import read
from balance_report import save
from budget_run import MODES, schedule
from selection_report import COSTS, EFFECTS, check_solve, summarize_campaign, working_set
from selection_run import KEY, TRACE

SUMMARY = KEY + [m+"_ms" for m in MODES] + ["bytes", "minimum"]
PAIRS = [("v2", "adaptive"), ("combined", "adaptive"), ("steps", "adaptive"),
         ("v2", "steps"), ("combined", "v2"), ("combined", "steps")]


def budget(key):
    _, nx, ny, _, ranks, team = key
    size = working_set(nx, ny, ranks, team)
    return size, 120 if 2**20 < size <= 4*2**20 else 192


def viable(key):
    _, _, ny, _, ranks, team = key
    return ranks > 1 and team > 1 and ny//ranks >= 4*team


def direct_combined(key):
    return viable(key) and 0 < key[3] < budget(key)[1]


def check_budget(reader, trial, seconds):
    _, _, _, _, steps, ranks, _, _, _, mode = trial
    if mode == "v2" or not viable(trial[1:7]):
        # V2 and nonviable layouts retain the old baseline fallback.
        return check_solve(reader, trial, seconds)
    minimum = 120 if mode == "steps" else budget(trial[1:7])[1]
    if steps < minimum:
        # Exactly one combined region. The fixed split is implicit in choice 4.
        for rank in range(ranks):
            row = read(reader, (*trial, 1, rank, steps), len(TRACE))
            if row[1] != 4 or any(row[:1]+row[2:]):
                raise ValueError("expected a direct combined solve without a probe")
        return (0, 0, 0, 1, 0, 0, steps, 0.0)
    return check_solve(reader, trial, seconds, minimum)


def summarize(directory):
    return summarize_campaign(directory, schedule, MODES, PAIRS, check_budget,
                              lambda key, times, stats: budget(key))


def describe(summary, effects, costs):
    """Contrast comparable routes, without pooling elapsed times across jobs."""
    fields = {row[:6] for row in summary}
    short = {k for k in fields if direct_combined(k)}
    old_fallback = {k for k in short if k[3] < 64}
    # Count decisions per solve. A change can also be an absorbed tail.
    counts = {(r[:6], r[6]): r[7] for r in costs}
    fewer = {k for k in fields if counts[k, "adaptive"] < counts[k, "v2"]}
    specific = {k for k in fields if counts[k, "adaptive"] < counts[k, "steps"]}
    groups = [("all", fields), ("direct combined", short),
              ("old baseline", old_fallback), ("skipped probe", short-old_fallback),
              ("merged tail", fewer-short), ("unchanged", fields-short-fewer),
              ("extra skips vs uniform", specific)]
    lines = []
    for name, keys in groups:
        if not keys:
            continue
        lines.append(f"{name}   groups={len(keys)}   paired rounds={8*len(keys)}")
        for control in ("v2", "combined", "steps"):
            rows = [r for r in effects if r[:6] in keys and r[6:8] == (control, "adaptive")]
            savings = [1-1/r[8] for r in rows]
            lines.append(f"  V3 vs {control:<8}  wins={sum(r[-1] for r in rows):3d}"
                         f"  lower medians={sum(x>0 for x in savings):2d}"
                         f"  median time saving={median(savings):+.2%}")
    for mode in MODES[1:]:
        rows = [r for r in costs if r[6] == mode]
        lines.append(mode+"   "+"   ".join(f"{COSTS[i]}={sum(r[i] for r in rows)}"
                                         for i in range(7,14)))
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
    print(describe(summary, effects, costs))
