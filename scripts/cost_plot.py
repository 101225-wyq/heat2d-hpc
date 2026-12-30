"""Compare first-sweep choices, predicted costs and paired solve times."""
import argparse
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from direction_report import read
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL

SWEEPS = {"line-xyx": "X", "line-yxy": "Y"}


def load(path, baseline="adaptive", candidate="sweep-cost"):
    groups = {}
    for row in read(path):
        key = int(row["nx"]), row["layout"], int(row["rx"]), int(row["ry"])
        methods = groups.setdefault(key, {})
        name = row["method"]
        if (name in methods or row["nx"] != row["ny"]
                or not 0 < float(row["total_ms"]) <= float(row["p90_ms"]) < float("inf")):
            raise ValueError(f"duplicate method or invalid measurement for {key} {name}")
        methods[name] = row
    if not groups:
        raise ValueError("empty cost summary")
    for key, methods in groups.items():
        if methods.keys() != {"none", "line-xyx", "line-yxy", baseline, candidate}:
            raise ValueError(f"incomplete comparison for {key}")
        old, new = methods[baseline], methods[candidate]
        split, rounds = new["split"], int(new["rounds"])
        if (split not in ("prior", "holdout") or not 0 <= int(new["wins"]) <= rounds or rounds <= 0
                or any(r["split"] != split or int(r["rounds"]) != rounds for r in methods.values())):
            raise ValueError(f"inconsistent split or rounds for {key}")
        for row in (old, new):
            chosen = row["chosen"]
            if (chosen not in SWEEPS or int(row["iterations"]) != int(methods[chosen]["iterations"])
                    or not 0 < float(row["selection_us"]) < 1000*float(row["total_ms"])):
                raise ValueError(f"inconsistent selector result for {key}")
        gain = 100*(1-float(new["total_ms"])/float(old["total_ms"]))
        predicted = float(new["predicted_cost_ratio"])
        x, y = (float(methods[m]["advance_ms"]) for m in SWEEPS)
        if not (isfinite(gain) and 0 < predicted < float("inf") and x > 0 and y > 0
                and 0 < x/y < float("inf")):
            raise ValueError(f"invalid cost ratio for {key}")
        yield old, new, predicted, x/y, gain


def plot(data, out):
    rows = list(load(data))
    groups = {s: [r for r in rows if r[0]["split"] == s] for s in ("prior", "holdout")}
    length = len(rows) + sum(bool(g) for g in groups.values())
    height = 2.54 + .37*length
    fig = plt.figure(figsize=(16, height))
    ax = fig.add_axes([.031, .98/height, .938, (height-1.9)/height])
    ax.set_xlim(0, 100)
    ax.set_ylim(length-.5, -2)
    ax.set_axis_off()

    def label(x, y, text, color=INK, align="left", bold=False, size=10.3):
        ax.text(x, y, text, color=color, va="center", ha=align,
                weight="bold" if bold else "normal", fontsize=size)

    fig.text(.031, 1-.4/height, "Heat2D   /   Which axis should PCG sweep first?",
             color=INK, fontsize=18, weight="bold")
    fig.text(.031, 1-.72/height, "Serial PCG    ·    adaptive → sweep-cost    ·    32 steps per solve    ·    "
             "Total time includes selection. Wins count rounds where sweep-cost finished faster.",
             color=MUTED, fontsize=10.5)
    for x, title, note in ((4.3, "Grid", "n   /   layout"), (13, "Factors", "x / y"),
                           (19.1, "First", "old → new"), (29.1, "XYX / YXY", ""),
                           (40.3, "Iterations", "old → new"), (51.2, "Selection (µs)", "old → new"),
                           (63.4, "Total (ms)", "old → new"), (73, "Wins", "paired"),
                           (88.5, "Time saved vs adaptive", "")):
        label(x, -1.48, title, align="center", bold=True, size=10.2)
        if note:
            label(x, -.9, note, color=MUTED, align="center", size=9.2)
    scale = 7.9/max(1., max(abs(r[-1]) for r in rows))
    zero = 85.6
    for x, note in ((26.45, "model"), (31.75, "actual"), (zero, "slower    |    faster")):
        label(x, -.9, note, color=MUTED, align="center", size=9.2)
    y = 0
    for split, items in groups.items():
        if not items:
            continue
        ax.axhspan(y-.5, y+.5, color="#eef4fa", lw=0)
        title = "Prior cases" if split == "prior" else "Held-out cases"
        changed = sum(r[0]["chosen"] != r[1]["chosen"] for r in items)
        first, last = (sum(float(r[i]["total_ms"]) for r in items) for i in (0, 1))
        label(.45, y, f"{title}     /     First axis changed in {changed} of {len(items)}"
              f"     /     Sum of median times     {first:,.2f} → {last:,.2f} ms", BLUE, bold=True)
        y += 1
        ax.vlines(zero, y-.5, y+len(items)-.5, color=MUTED, lw=.8)
        for old, new, predicted, observed, gain in items:
            label(0, y, f'{new["nx"]}   {new["layout"]}')
            label(13, y, f'{new["rx"]}/{new["ry"]}', align="center")
            before, after = (SWEEPS[r["chosen"]] for r in (old, new))
            label(19.1, y, f"{before} → {after}", BLUE if before != after else MUTED,
                  "center", bold=before != after)
            label(26.45, y, f"{predicted:.3f}", MUTED, "center")
            label(31.75, y, f"{observed:.3f}", INK, "center")
            for x, end, key, fmt in ((39.3, 44.6, "iterations", ",d"), (50, 56.3, "selection_us", ".2f"),
                                     (62.15, 69.25, "total_ms", ".2f")):
                cast = int if key == "iterations" else float
                label(x, y, format(cast(old[key]), fmt), MUTED, "right")
                label(x+1.25, y, "→", MUTED, "center")
                label(end, y, format(cast(new[key]), fmt), INK, "right")
            label(73, y, f'{new["wins"]}/{new["rounds"]}', align="center")
            color = TEAL if gain > 0 else RUST if gain < 0 else MUTED
            ax.barh(y, scale*gain, left=zero, color=color, height=.33)
            text = f"{gain:+.1f}%" if abs(gain) >= .05 else "≈0.0%"
            label(100, y, text, color, "right", bold=True)
            ax.axhline(y+.5, color=GRID, lw=.6)
            y += 1
    fig.text(.031, .58/height, "n counts intervals per axis. Factors are compression ratios. X means XYX and Y means YXY. "
             "XYX / YXY compares fixed-sweep times excluding setup. Values above 1 favor Y.",
             color=MUTED, fontsize=10)
    fig.text(.031, .28/height, "Selection and total times are medians. Time saved = 1 − sweep-cost median / adaptive median. "
             "Small differences can reflect timing noise.", color=MUTED, fontsize=10)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=132, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    plot(args.data, args.out)
