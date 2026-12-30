"""Replay placement controls, using only the archived CPU topology and traces."""
import argparse
import csv
import json
from math import isfinite
from pathlib import Path
from statistics import median, quantiles

from balance_report import save
import budget_local
from selection_report import read_campaign
from stability_run import FOCUS, LOAD, ORDER, PLACEMENTS, mad, screen_jobs

HISTORY = Path(__file__).resolve().parents[1]/"evidence/hybrid-budget/local"
HEADER = ("layout mode solves median_ms p90_ms mad_ratio pos1_ms pos2_ms pos3_ms pos4_ms "
          "fixed_gap fixed_mad lite_zero lite_cap lite_mixed").split()


def check_load(folder, layout, jobs, reorder=None):
    """Check the CPU list, start gate, load samples and order before using any times."""
    groups = json.loads((folder.parent/"topology.json").read_text())
    if (not isinstance(groups, list) or len(groups) < 16
            or any(not isinstance(g, list) or not g for g in groups)):
        raise ValueError("missing CPU groups")
    ids = [c for g in groups for c in g]
    if any(type(c) is not int or c < 0 for c in ids) or len(ids) != len(set(ids)):
        raise ValueError("invalid or duplicate CPU")
    cores = [g[0] for g in groups[:16]]
    if layout not in PLACEMENTS:
        raise ValueError("unknown placement")
    selected = {"front": cores[:8], "back": cores[8:], "spread": cores[1::2]}[layout]
    records = []
    with (folder/"load.csv").open(newline="") as source:
        lines = csv.reader(source)
        if next(lines, []) != LOAD:
            raise ValueError("invalid load header")
        for _, batch, nx, ny, steps, ranks, team in jobs:
            row = next(lines, [])
            if not 0 < ranks*team <= len(selected):
                raise ValueError("invalid CPU count")
            base = selected[:ranks*team]
            mapped = base if reorder is None else reorder(base,batch)
            if sorted(mapped)!=sorted(base):
                raise ValueError("changed CPU set")
            cpus = "|".join(map(str, mapped))
            key = [layout, cpus, batch, *map(str, (nx, ny, steps, ranks, team))]
            if len(row) != len(LOAD) or row[:8] != key:
                raise ValueError("missing or mismatched load record")
            r = dict(zip(LOAD, row))
            for field in LOAD[8:]:
                r[field] = int(r[field]) if field in ("attempts", "swap_pages") else float(r[field])
                if not isfinite(r[field]) or r[field] < 0:
                    raise ValueError(f"invalid {field}")
            if not (1 <= r["attempts"] <= 60 and r["pre_busy"] <= .05
                    and r["pre_busy"] <= r["pre_max"] <= .25
                    and r["pre_max"] <= ranks*team*r["pre_busy"] + 1e-12):
                raise ValueError("invalid quiet start")
            # swap_pages covers the run, not the quiet sample before it.
            if (max(r["other_busy"], r["cpu_stall"]) > 1 or not r["duration"]
                    or not r["started"] or (records and r["started"] <
                    records[-1]["started"] + records[-1]["duration"])):
                raise ValueError("invalid load or overlapping run")
            records.append(r)
        if next(lines, None) is not None:
            raise ValueError("extra load record")
    return records


def metrics(layout, sources):
    # Reuse the full audit of BOTH fields, rank decisions, round keys and balanced order.
    modes = budget_local.MODES
    times = {m: [] for m in modes}
    positions = {m: [[] for _ in range(4)] for m in modes}
    shifts = []
    for folder, jobs in sources:
        runs, _ = read_campaign(folder, lambda: jobs, modes, budget_local.check_local)
        for key, samples in runs.items():
            if key[1:] == FOCUS:
                for mode in modes:
                    times[mode].extend(samples[mode])
        for name in ("timings", "decisions"):
            with (folder/(name+".csv")).open(newline="") as source:
                for row in csv.DictReader(source):
                    if tuple(int(row[k]) for k in ("nx","ny","steps","ranks","threads")) != FOCUS:
                        continue
                    if name == "timings":
                        positions[row["mode"]][int(row["position"])-1].append(float(row["seconds"]))
                    elif row["mode"] == "lite":
                        if row["rank"] == "0":
                            shifts.append([])
                        shifts[-1].append(int(row["shift"]))

    a, b = times["combined"], times["adaptive"]
    gap = median(abs(x/y-1) for x,y in zip(a,b,strict=True))
    pooled = mad(a+b)
    _, ny, _, ranks, team = FOCUS
    cap = (ny//ranks)//team//8
    extremes = (sum(s.count(0) for s in shifts), sum(s.count(cap) for s in shifts),
                sum(0 in s and cap in s for s in shifts))
    rows = []
    for mode in modes:
        t = times[mode]
        p90 = quantiles(t, n=10, method="inclusive")[-1]
        pos = [1000*median(p) for p in positions[mode]]
        rows.append((layout, mode, len(t), 1000*median(t), 1000*p90, mad(t),
                     *pos, gap, pooled, *(extremes if mode == "lite" else ("",)*3)))
    return rows


def summarize(screen):
    rows = metrics("historical", [(HISTORY/b, list(budget_local.schedule()))
                                  for b in budget_local.BLOCKS])
    sources = {name: [] for name in PLACEMENTS}
    loads = []
    for i, order in enumerate(ORDER):
        for layout in order:
            folder = screen/f"{i+1}-{layout}"
            jobs = screen_jobs(i)
            loads.extend(check_load(folder, layout, jobs))
            sources[layout].append((folder, jobs))
    if any(a["started"]+a["duration"] > b["started"] for a,b in zip(loads,loads[1:])):
        raise ValueError("screen order changed or trials overlapped")
    for layout in PLACEMENTS:
        rows.extend(metrics(layout, sources[layout]))
    return rows, loads


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("screen", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows, loads = summarize(args.screen)
    args.output.mkdir(parents=True, exist_ok=True)
    save(args.output/"jitter.csv", HEADER, rows)
    for row in rows:
        if row[1] == "lite":
            print(f"{row[0]}  fixed gap {row[10]:.2%}  pooled MAD/median {row[11]:.2%}  "
                  f"V3.1 median {row[3]:.2f} ms  P90 {row[4]:.2f} ms  MAD/median {row[5]:.2%}  "
                  f"zero {row[12]}  capped {row[13]}  mixed {row[14]}")
    print(f"{len(loads)} launches  max pre-start mean {max(r['pre_busy'] for r in loads):.2%}  "
          f"max outside CPU busy {max(r['other_busy'] for r in loads):.2%}  "
          f"max PSI {max(r['cpu_stall'] for r in loads):.2%}  "
          f"swapped pages {sum(r['swap_pages'] for r in loads)}")
