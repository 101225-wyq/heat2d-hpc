"""Show solve-time percentiles and changes from periodic rebalancing by CPU placement."""
import argparse
import csv
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from selection_plot import GRID, INK

LAYOUTS = ("spread", "front", "back")
CONTROLS = ("fixed", "once", "periodic")
QUANTILES = ("p10_ms", "median_ms", "p90_ms")
TEAL, RUST = "#007e72", "#b44918"


def load(source):
    rows = {}
    with source.open(newline="") as f:
        reader = csv.DictReader(f)
        required = {"stage", "layout", "mode", "n", "over120", *QUANTILES}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError("missing summary columns")
        for row in reader:
            if row["stage"] != "confirm":
                continue
            key = row["layout"], row["mode"]
            q = tuple(float(row[k]) for k in QUANTILES)
            n, over = int(row["n"]), int(row["over120"])
            if (key in rows or not row["mode"] or not 0 <= over <= n or not n
                    or not 0 < q[0] <= q[1] <= q[2] or not isfinite(q[2])):
                raise ValueError(f"invalid or duplicate confirmation row {key}")
            rows[key] = q, over, n
    extra = {mode for _, mode in rows} - set(CONTROLS)
    if len(extra) != 1:
        raise ValueError("expected a fourth strategy alongside fixed, once and periodic")
    modes = (*CONTROLS, *extra)
    if rows.keys() != {(layout, mode) for layout in LAYOUTS for mode in modes}:
        raise ValueError("incomplete or unexpected confirmation layout")
    return rows, modes


def plot(source, output):
    rows, modes = load(source)
    plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "axes.edgecolor": GRID})
    fig = plt.figure(figsize=(15, 8.3))
    fig.text(.035, .925, "Heat2D   /   How often should threads rebalance their rows?",
             fontsize=21, weight="bold")
    fig.text(.035, .873, "2048 × 2048 interior points     /     96 steps     /     "
             "4 MPI ranks × 2 OpenMP threads     /     Independent builds", fontsize=12)
    left, width = .225, .337
    ax = fig.add_axes([left, .205, width, .585])
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set(ylim=(13.85, -.9), yticks=[], xlabel="Solve time (ms)")
    ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.tick_params(axis="x", length=0, pad=6)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, linewidth=.8)
    ax.axvline(120, color=RUST, lw=1.3, ls="--")
    ax.margins(x=.07)

    def label(x, y, text, color=INK, bold=False):
        ax.text((x-left)/width, y, text, transform=ax.get_yaxis_transform(),
                ha="left" if x < left else "right", va="center", color=color,
                weight="bold" if bold else "normal")

    columns = (.035, .11, .616, .675, .731, .814, .88, .965)
    titles = ("Layout", "Strategy", "P10", "Median", "P90", "Δ Median", "Δ P90", ">120 ms")
    for x, title in zip(columns, titles, strict=True):
        fig.text(x, .807, title, ha="left" if x < left else "right", weight="bold")
    fig.text(left, .807, "P10 to P90 with median", weight="bold")
    for i, layout in enumerate(LAYOUTS):
        base = rows[layout, "periodic"][0]
        label(columns[0], 5*i, layout.capitalize(), bold=True)
        if i:
            ax.axhline(5*i-1, xmin=(.035-left)/width, xmax=(.965-left)/width,
                       clip_on=False, color=GRID, lw=1)
        for j, mode in enumerate(modes):
            y = 5*i+j
            q, over, n = rows[layout, mode]
            color = ("#738aa1", "#50687f", "#2263a0", TEAL)[j]
            label(columns[1], y, mode, color, bold=j >= 2)
            ax.plot([q[0], q[2]], [y, y], color=color, lw=2, marker="|", ms=9)
            ax.scatter(q[1], y, color=color, edgecolor="white", s=68, zorder=3)
            for x, value in zip(columns[2:5], q, strict=True):
                label(x, y, f"{value:.2f}")
            for k, x in enumerate(columns[5:7], 1):
                change = 100*(q[k]/base[k]-1)
                if mode == "periodic" or abs(change) < .005:
                    label(x, y, "ref" if mode == "periodic" else "0.00%")
                else:
                    label(x, y, f"{change:+.2f}%", TEAL if change < 0 else RUST)
            label(columns[-1], y, f"{over} / {n}")
    fig.text(.035, .081, "Percentiles are in milliseconds. Changes compare each strategy "
             "with periodic in the same layout. Negative values mean shorter times.")
    fig.text(.035, .042, "The dashed line marks 120 ms. The last column counts solves "
             "above that threshold out of all timed solves. Warmups are excluded.")
    fig.savefig(output, dpi=140, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.summary, args.output)
