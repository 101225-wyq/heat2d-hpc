"""Front placement. Separate diagnostic sequences from timed eight-step comparisons."""
import argparse
import csv
from itertools import groupby
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from selection_plot import GRID, INK

BLUE, TEAL, RUST, MUTED = "#2263a0", "#00766b", "#b34516", "#546f85"
BASE = "8,24"


def load(directory):
    series = {}
    with (directory/"diagnostics.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            if row["stage"] != "survey":
                continue
            key = row["job"], int(row["rep"])
            wall, primary = float(row["ms"]), float(row["primary_ms"])
            if (key in series or row["spec"] != BASE or not 0 < primary <= wall
                    or not isfinite(wall)):
                raise ValueError(f"invalid diagnostic sample {key}")
            series[key] = wall, primary
    keys = [(f"d{job}", rep) for job in range(1, 7) for rep in range(1, 13)]
    if series.keys() != set(keys):
        raise ValueError("expected six complete 12-solve diagnostic jobs")

    groups = {"Screen 1": {}, "Screen 2": {}, "Confirm": {}, "Paired": {}, "Cap": {}, "Repeat": {}}
    with (directory/"summary.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            stage = row["stage"]
            if stage not in ("screen", "confirm", "paired", "cap", "repeat"):
                continue
            name = "Screen "+row["panel"] if stage == "screen" else stage.title()
            spec = row["spec"]
            q = tuple(float(row[k]) for k in ("p10_ms", "median_ms", "p90_ms"))
            n, over = int(row["n"]), int(row["over100"])
            if (name not in groups or not spec or spec in groups[name] or
                    not 0 < q[0] <= q[1] <= q[2] or not isfinite(q[2]) or
                    not n or not 0 <= over <= n):
                raise ValueError(f"invalid timing summary {name} {spec}")
            groups[name][spec] = q, over, n
    for name, group in groups.items():
        if BASE not in group or len(group) != (4 if name.startswith("Screen") else 2):
            raise ValueError(f"incomplete {name}")
    if set(groups["Paired"]) != set(groups["Confirm"]):
        raise ValueError("inconsistent candidate")
    return [series[key] for key in keys], groups


def diagnostics(fig, series):
    ax = fig.add_axes([.068, .643, .575, .155])
    scatter = fig.add_axes([.739, .643, .224, .155])
    for a in (ax, scatter):
        a.spines[["top", "left", "right"]].set_visible(False)
        a.set_axisbelow(True)
        a.grid(axis="y", color=GRID, lw=.8)
        a.tick_params(length=0, pad=6)
        a.yaxis.set_major_locator(MaxNLocator(nbins=5))
    longest = 0
    for job in range(6):
        offset = 12*job
        wall, primary = zip(*series[offset:offset+12])
        if job:
            ax.axvline(offset+.5, color=GRID, lw=1)
        for slow, indices in groupby(range(12), key=lambda i: wall[i] > 100):
            ids = list(indices)
            if slow:
                longest = max(longest, len(ids))
                if len(ids) >= 2:
                    ax.axvspan(offset+ids[0]+.5, offset+ids[-1]+1.5, color="#ffeadf", zorder=0)
        x = range(offset+1, offset+13)
        colors = [RUST if t > 100 else BLUE for t in wall]
        ax.plot(x, wall, color="#8ba1b2", lw=1.3)
        ax.scatter(x, wall, c=colors, s=31, zorder=3, edgecolors="white", linewidths=.6)
        scatter.scatter(wall, primary, c=colors, s=27, alpha=.83, edgecolors="white", linewidths=.4)
    ax.axhline(100, color=RUST, ls="--", lw=1)
    ax.set(xlim=(.5, 72.5), ylabel="Solve time (ms)", xticks=[6.5+12*i for i in range(6)],
           xticklabels=[f"Job {i}" for i in range(1, 7)])
    ax.margins(y=.1)
    scatter.set(xlabel="Solve time (ms)", ylabel="Slowest primary thread\ncompute time (ms)")
    scatter.xaxis.set_major_locator(MaxNLocator(nbins=5))
    fig.text(.034, .842, "01    Diagnostic runs   /   Adjust after steps 8 and 24", fontsize=14, weight="bold")
    fig.text(.963, .842, f"Longest run above 100 ms    {longest} solves",
             ha="right", color=RUST, weight="bold")
    fig.text(.068, .578, "Each job shows 12 solves in order. Shading marks consecutive solves above 100 ms.",
             color=MUTED, fontsize=10)


def comparison(fig, groups):
    fig.text(.034, .524, "02    Timed runs   /   Adjustment steps and conditional cap relief", fontsize=14, weight="bold")
    left, width = .241, .373
    ax = fig.add_axes([left, .09, width, .375])
    ax.spines[["top", "left", "right"]].set_visible(False)
    rows = sum(len(group) for group in groups.values()) + len(groups) - 1
    ax.set(ylim=(rows-.25, -.75), yticks=[], xlabel="Solve time (ms)")
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, lw=.8)
    ax.tick_params(length=0, pad=6)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=7))
    ax.axvline(100, lw=1, color=RUST, ls="--")
    ax.margins(x=.06)
    columns = (.034, .136, left, .686, .773, .856, .963)
    titles = ("Stage", "Steps", "P10 to P90 with median", "P10", "Median", "P90", ">100 ms")
    for x, title in zip(columns, titles, strict=True):
        fig.text(x, .48, title, weight="bold", ha="left" if x <= left else "right")

    def label(x, y, text, color=INK, bold=False):
        ax.text((x-left)/width, y, text, transform=ax.get_yaxis_transform(), va="center",
                ha="left" if x < left else "right", color=color, weight="bold" if bold else "normal")

    start = 0
    for name, group in groups.items():
        highlight = name in ("Confirm", "Paired", "Cap", "Repeat")
        if start:
            ax.axhline(start-1, xmin=(columns[0]-left)/width, xmax=(columns[-1]-left)/width,
                       clip_on=False, lw=1, color=GRID)
        label(columns[0], start, name, bold=True)
        for j, spec in enumerate(sorted(group, key=lambda s: s != BASE)):
            y = start+j
            q, over, n = group[spec]
            color = BLUE if spec == BASE else TEAL if highlight else MUTED
            label(columns[1], y, spec.replace(",", ", "), color, bold=highlight)
            ax.plot([q[0], q[2]], [y, y], color=color, lw=2, marker="|", ms=9)
            ax.scatter(q[1], y, color=color, edgecolor="white", s=66, zorder=3)
            for x, t in zip(columns[3:6], q, strict=True):
                label(x, y, f"{t:.2f}", bold=highlight)
            label(columns[-1], y, f"{over} / {n}")
        start += len(group) + 1
    fig.text(.034, .046, "Cap and Repeat use the same steps. +cap allows up to 64 rows after a previous 32-row shift.",
             color=MUTED, fontsize=10)
    fig.text(.034, .024, "Times in milliseconds. Compare each schedule with the blue reference in the same stage. "
             "Warmups are excluded.", color=MUTED, fontsize=10)


def plot(directory, output):
    series, groups = load(directory)
    plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": GRID})
    fig = plt.figure(figsize=(15, 14))
    fig.text(.034, .943, "Heat2D   /   Slow solves and the timing of row adjustments", fontsize=21, weight="bold")
    fig.text(.034, .898, "Front placement     /     2048 × 2048 interior points     /     96 steps     /     "
             "4 MPI ranks × 2 OpenMP threads     /     8-step blocks", fontsize=12)
    diagnostics(fig, series)
    comparison(fig, groups)
    fig.savefig(output, dpi=140, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
