"""Compare adaptive and fixed tile PCG with symmetric line sweeps across grid layouts."""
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

METHODS = {"block-xy": RUST, "block-auto": TEAL, "line-yxy": BLUE}
ORDER = ("uniform", "first", "last", "cross", "inner-even", "inner-odd", "ends", "split", "adjacent")


def load(path):
    grids, rounds = {}, set()
    for row in read(path):
        method = row["method"]
        if method not in METHODS:
            continue
        n, layout = int(row["nx"]), row["layout"]
        group = grids.setdefault(n, {}).setdefault(layout, {})
        count, elapsed = int(row["iterations"]), float(row["total_ms"])
        if (method in group or not layout or int(row["ny"]) != n or n <= 0 or
                count <= 0 or not (isfinite(elapsed) and elapsed > 0)):
            raise ValueError(f"invalid or duplicate record for {n}, {layout}, {method}")
        group[method] = count, elapsed
        rounds.add(int(row["rounds"]))
    if len(rounds) != 1 or min(rounds) < 1:
        raise ValueError("expected one common sample count")
    for n, layouts in grids.items():
        for layout, group in layouts.items():
            if group.keys() != METHODS.keys():
                raise ValueError(f"incomplete comparison for {n}, {layout}")
    return grids, rounds.pop()


def panel(ax, layouts, metric, title):
    names = [key for key in ORDER if key in layouts] + sorted(layouts.keys()-set(ORDER))
    ax.set_title(title, loc="left", pad=12, weight="bold", fontsize=13)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=8)
    ax.set_yticks(range(len(names)), names if metric == 0 else [])
    ax.set_ylim(len(names)-.5, -.5)
    ax.set_xlim(0, 1.045*max(v[metric] for g in layouts.values() for v in g.values()))
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    ax.grid(axis="x", color=GRID, lw=.8)
    ax.set_axisbelow(True)
    for i, name in enumerate(names):
        if i:
            ax.axhline(i-.5, color=GRID, lw=.8)
        group = layouts[name]
        best = min(v[metric] for v in group.values())
        for offset, (method, color) in zip((-.265, 0, .265), METHODS.items()):
            value = group[method][metric]
            y = i+offset
            ax.barh(y, value, height=.18, color=color)
            ax.text(1.205, y, f"{value:,}" if metric == 0 else f"{value:,.2f}",
                    transform=ax.get_yaxis_transform(), va="center", ha="right",
                    color=color, weight="bold" if value == best else "normal", fontsize=10.5)


def plot(data, out):
    grids, rounds = load(data)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "text.color": INK,
                         "xtick.color": MUTED, "ytick.color": INK})
    # Allocate a constant physical height per layout, even for a partial grid sweep.
    height = 1.94 + sum(.98*len(g)+.91 for g in grids.values())
    fig = plt.figure(figsize=(13, height))
    fig.text(.042, 1-.42/height, "Heat2D   /   Block placement on nonuniform grids",
             fontsize=20, weight="bold")
    fig.text(.043, 1-.78/height, f"Serial CPU     ·     {rounds} timed solves per method and layout",
             color=MUTED, fontsize=12)
    labels = ("Fixed  (block-xy)", "Adaptive  (block-auto)", "Symmetric lines  (line-yxy)")
    handles = [Patch(color=color, label=label) for color, label in zip(METHODS.values(), labels)]
    fig.legend(handles=handles, loc="center left", ncol=3, frameon=False, borderaxespad=0,
               bbox_to_anchor=(.043, 1-1.12/height), handlelength=1.5, columnspacing=2.6)
    top = height-1.86
    for n in sorted(grids):
        layouts = grids[n]
        h = .98*len(layouts)
        left, right = [fig.add_axes([x, (top-h)/height, .318, h/height]) for x in (.128, .573)]
        panel(left, layouts, 0, f"{n} × {n} intervals   /   Total iterations")
        panel(right, layouts, 1, "Median total wall time (ms)")
        top -= h+.91
    fig.text(.043, .21/height, "Bold values mark the minimum within each layout and metric. "
             "Axis ranges vary by grid size.", fontsize=10.5, color=MUTED)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    plot(args.data, args.out)
