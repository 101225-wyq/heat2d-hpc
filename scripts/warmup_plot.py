"""Show the change in target time alongside the cost of an extra warmup group."""
import argparse
import csv
from itertools import product
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, PercentFormatter

from front_plot import BLUE, GRID, INK, MUTED, TEAL

SCOPES = {"fresh": "Fresh job", "shared": "Shared job"}
MODES = {"D": ("D   Direct", BLUE), "W": ("W   Warmup", TEAL)}
COLUMNS = {"target": "Target only", "compute": "With warmup", "span": "Full interval"}


def load(directory):
    rows = {}
    with (directory/"summary.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            key = r["scope"], r["mode"]
            if key in rows:
                raise ValueError(f"duplicate summary {key}")
            n, slow = int(r["n"]), int(r["slow_first"])
            data = {k: float(r[k]) for k in ["first_ms"] +
                    [p+s for p in COLUMNS for s in ("_ms", "_p90_ms")]}
            if (not 0 <= slow <= n or n <= 0 or data["first_ms"] > data["target_ms"]
                    or not all(isfinite(t) and t > 0 for t in data.values())
                    or any(data[p+"_ms"] > data[p+"_p90_ms"] for p in COLUMNS)):
                raise ValueError(f"invalid summary {key}")
            rows[key] = dict(data, n=n, slow=slow)
    if set(rows) != set(product(SCOPES, MODES)):
        raise ValueError("expected both policies for fresh and shared jobs")
    return rows


def label(fig, x, y, text, color=INK, size=11, bold=False, right=False):
    fig.text(x, y, text, fontsize=size, color=color, va="center",
             ha="right" if right else "left", weight="bold" if bold else "normal")


def panel(fig, x, width, bottom, height, limit):
    ax = fig.add_axes([x, bottom, width, height])
    ax.set(xlim=(0, limit), ylim=(3.5, -.5), yticks=[])
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(length=0, pad=5, labelsize=9, colors=MUTED)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=3))
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, lw=.8)
    ax.axhline(1.5, lw=1, color=GRID)
    return ax


def row_labels(fig, rows, bottom, height):
    y = bottom+height+.02
    label(fig, .032, y, "Launch", bold=True)
    label(fig, .14, y, "Policy", bold=True)
    for i, (scope, mode) in enumerate(product(SCOPES, MODES)):
        y = bottom+height*(3.5-i)/4
        if i % 2 == 0:
            label(fig, .032, y, SCOPES[scope], bold=True)
        name, color = MODES[mode]
        label(fig, .14, y, name, color, bold=True)
        yield i, y, color, rows[scope, mode]


def plot(directory, output):
    rows = load(directory)
    fig = plt.figure(figsize=(17, 10))
    label(fig, .032, .954, "Heat2D   /   Does an extra warmup group pay off?", size=22, bold=True)
    label(fig, .032, .907, "2048 × 2048 interior points     /     96 steps per solve     /     "
          "4 MPI ranks × 2 OpenMP threads     /     Six solves per group", MUTED, 12)

    label(fig, .032, .837, "01    Time for one target group", size=16, bold=True)
    label(fig, .967, .837, "Median to P90 (ms)    /    Common scale    /    Lower is faster",
          MUTED, right=True)
    bottom, height = .544, .192
    labels = list(row_labels(fig, rows, bottom, height))
    limit = 1.08*max(r[p+"_p90_ms"] for r in rows.values() for p in COLUMNS)
    for x, (p, title) in zip((.24, .485, .73), COLUMNS.items(), strict=True):
        ax = panel(fig, x, .098, bottom, height, limit)
        for dx, name in ((0, title), (.162, "Median"), (.221, "P90")):
            label(fig, x+dx, bottom+height+.02, name, bold=True, right=dx > 0)
        for i, y, color, r in labels:
            mid, high = r[p+"_ms"], r[p+"_p90_ms"]
            ax.plot([mid, high], [i, i], lw=2.5, color=color, marker="|", ms=10)
            ax.scatter(mid, i, color=color, edgecolor="white", s=78, zorder=3)
            label(fig, x+.162, y, f"{mid:.2f}", bold=True, right=True)
            label(fig, x+.221, y, f"{high:.2f}", right=True)

    label(fig, .032, .449, "02    First solve of the target group", size=16, bold=True)
    label(fig, .967, .449, "A slow first solve takes more than 100 ms", MUTED, right=True)
    bottom, height = .166, .189
    first = panel(fig, .24, .226, bottom, height, 1.12*max(100, *(r["first_ms"] for r in rows.values())))
    first.axvline(100, color=MUTED, ls="--", lw=1.2)
    upper = max(r["slow"]/r["n"] for r in rows.values())
    rate = panel(fig, .594, .185, bottom, height, min(1,max(.12,1.15*upper)))
    rate.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    for x, name in ((.24, "Median (ms)"), (.594, "Slow first solves")):
        label(fig, x, bottom+height+.02, name, bold=True)
    for x, name in ((.537, "Time"), (.893, "Slow / total"), (.967, "Share")):
        label(fig, x, bottom+height+.02, name, bold=True, right=True)
    for i, y, color, r in row_labels(fig, rows, bottom, height):
        share = r["slow"]/r["n"]
        first.barh(i, r["first_ms"], height=.43, color=color)
        rate.barh(i, share, height=.43, color=color)
        label(fig, .537, y, f"{r['first_ms']:.2f}", bold=True, right=True)
        label(fig, .893, y, f"{r['slow']} / {r['n']}", right=True)
        label(fig, .967, y, f"{share:.1%}", bold=True, right=True)

    label(fig, .032, .074, "D runs the target directly. W runs one extra group first. "
          "The middle column counts computation for both groups when W is used.", MUTED)
    label(fig, .032, .040, "The full interval also includes verification and reset between groups. "
          "MPI startup and checks after the target are excluded.", MUTED)
    fig.savefig(output, dpi=140, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
