"""Show the effect of extending PCG tiles to three nodes on each axis."""
import argparse
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

from direction_report import read
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL

ORDER = ("adjacent", "shifted", "left-two", "right-two", "x-two", "y-two",
         "triple", "inner-odd", "uniform")
LABELS = ("block-auto  (up to 2 × 2)", "block-var  (up to 3 × 3)", "Faster single line  (x or y)")
COLORS = (RUST, TEAL, BLUE)


def load(path):
    groups, choices, rounds = {}, {}, set()
    for row in read(path):
        method = row["method"]
        if method not in ("block-auto", "block-var", "line-x", "line-y"):
            continue
        n, layout = int(row["nx"]), row["layout"]
        key = n, layout
        group = groups.setdefault(key, {})
        count, time = int(row["iterations"]), float(row["total_ms"])
        line = row["best_line"]
        if (not layout or int(row["ny"]) != n or n < 1 or method in group or
                count < 1 or not isfinite(time) or time <= 0 or line not in ("line-x", "line-y")
                or line != choices.setdefault(key, line)):
            raise ValueError(f"invalid record for {key} {method}")
        rounds.add(int(row["rounds"]))
        group[method] = count, time
    if len(rounds) != 1 or min(rounds) < 1:
        raise ValueError("expected one common sample count")
    grids = {}
    for (n, name), group in groups.items():
        line = choices[n, name]
        if len(group) != 4 or group[line][1] != min(group[m][1] for m in ("line-x", "line-y")):
            raise ValueError(f"incomplete data or inconsistent line for {n} {name}")
        grids.setdefault(n, {})[name] = group["block-auto"], group["block-var"], group[line], line[-1]
    return grids, rounds.pop()


def panel(ax, rows, metric, title):
    names = [key for key in ORDER if key in rows] + sorted(rows.keys()-set(ORDER))
    ax.set_title(title, loc="left", pad=10, weight="bold", fontsize=12)
    ax.spines[:].set_visible(False)
    ax.set_ylim(len(rows)-.5, -.5)
    ax.set_xlim(0, 1.04*max(value[metric] for row in rows.values() for value in row[:3]))
    ax.set_yticks(range(len(rows)), names if metric == 0 else [])
    ax.tick_params(length=0, pad=7)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    ax.grid(axis="x", color=GRID, lw=.75)
    ax.set_axisbelow(True)
    for index, name in enumerate(names):
        if name == "adjacent":
            ax.axhspan(index-.5, index+.5, color="#e7f6f3", zorder=-2)
            if metric == 0:
                ax.get_yticklabels()[index].set_weight("bold")
        elif index:
            ax.axhline(index-.5, color=GRID, lw=.8)
        row = rows[name]
        values = [v[metric] for v in row[:3]]
        for j, (value, color) in enumerate(zip(values, COLORS)):
            y = index + (j-1)*.27
            ax.barh(y, value, height=.18, color=color)
            label = f"{value:,}" if metric == 0 else f"{value:,.2f}"
            if j == 2:
                label = f"{row[3]}   {label}"
            ax.text(1.21, y, label, transform=ax.get_yaxis_transform(), ha="right",
                    va="center", fontsize=9.5, weight="bold" if value == min(values) else "normal",
                    color=color)


def plot(data, out):
    grids, rounds = load(data)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
                         "xtick.color": MUTED, "ytick.color": INK})
    height = 1.92 + sum(.82*len(rows)+.87 for rows in grids.values())
    fig = plt.figure(figsize=(12.6, height))
    fig.text(.038, 1-.39/height, "Heat2D   /   Variable block length on refined grids",
             fontsize=18, weight="bold")
    fig.text(.04, 1-.72/height,
             f"Serial PCG   ·   {rounds} timed solves per method and layout   ·   "
             "Shaded rows show two consecutive short intervals near the center",
             color=MUTED, fontsize=10.5)
    fig.legend(handles=[Patch(color=c, label=label) for c, label in zip(COLORS, LABELS)],
               loc="center left", bbox_to_anchor=(.04, 1-1.04/height), ncol=3, frameon=False,
               borderaxespad=0, handlelength=1.6, columnspacing=2.8)
    top = height-1.72
    for n, rows in sorted(grids.items()):
        h = .82*len(rows)
        for metric, (x, title) in enumerate(((.123, f"{n} × {n} intervals   /   Total iterations"),
                                             (.566, "Median total wall time (ms)"))):
            ax = fig.add_axes([x, (top-h)/height, .316, h/height])
            panel(ax, rows, metric, title)
        top -= h+.87
    fig.text(.04, .22/height, "Bold numbers mark the lowest displayed value. "
             "The line direction is chosen by median time per layout. Axis scales vary by grid size.",
             color=MUTED, fontsize=9.5)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=132, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    plot(args.data, args.out)
