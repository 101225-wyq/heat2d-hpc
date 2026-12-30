"""Display all diagnostic rounds in time order and grouped by full-solve wall time."""
import argparse
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from round_report import stage_rows, KEYS, METRICS
from selection_plot import INK, GRID

GROUPS = (("Fastest 18", "#007e72", "o"),
          ("Middle 36", "#758da5", "o"),
          ("Slowest 18", "#c5511d", "D"))


def load(root):
    values = []
    for row in stage_rows(root.parent, root.name):
        if row[3] == "diag":
            t = dict(zip(KEYS + METRICS, row, strict=True))
            values.append(tuple(t[k] for k in ("ms", "worker_max_ms", "late_ms",
                                               "involuntary", "misses_klup")))
    return values


def plot(root, output):
    values = load(root)
    wall = [v[0] for v in values]
    order = sorted(range(len(wall)), key=wall.__getitem__)
    groups = order[:18], order[18:54], order[54:]
    plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": GRID})
    fig = plt.figure(figsize=(14.5, 8.3))
    grid = fig.add_gridspec(2, 4, left=.065, right=.97, top=.795, bottom=.18,
                            wspace=.32, hspace=.72, height_ratios=(.88,1))
    top = fig.add_subplot(grid[0, :])
    bottom = [fig.add_subplot(grid[1, j]) for j in range(4)]
    fig.text(.04, .924, "Heat2D   /   Variation across 72 instrumented solves",
             fontsize=21, weight="bold")
    fig.text(.04, .867, "2048 × 2048 interior points     /     96 steps     /     4 MPI ranks × 2 OpenMP threads",
             fontsize=12)
    for ax in [top, *bottom]:
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=.8, color=GRID)
        ax.tick_params(axis="both", length=0, pad=5)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    for i in range(6):
        start = 12*i
        if i % 2:
            top.axvspan(start+.5, start+12.5, color="#f2f6fa", zorder=-1)
        top.plot(range(start+1, start+13), wall[start:start+12], lw=1.1, c="#b6c6d5", zorder=1)
    top.set(xlim=(.5,72.5), ylabel="Wall time (ms)", xticks=[6.5+12*i for i in range(6)],
            xticklabels=[f"Batch {i+1}" for i in range(6)])
    top.margins(y=.1)
    for k, ((name, color, marker), ids) in enumerate(zip(GROUPS, groups, strict=True)):
        x = [wall[i] for i in ids]
        top.scatter([i+1 for i in ids], x, s=36, color=color, marker=marker,
                    edgecolor="white", linewidth=.6, label=name, zorder=2)
        for j, ax in enumerate(bottom, 1):
            y = [values[i][j] for i in ids]
            ax.scatter(x, y, s=33, color=color, marker=marker, alpha=.83,
                       edgecolor="white", linewidth=.45)
            ax.text(.04+.33*k, 1.046, f"{median(y):.2f}" if j != 3 else f"{median(y):g}",
                    color=color, weight="bold", transform=ax.transAxes, fontsize=11)
    top.legend(loc="lower right", bbox_to_anchor=(1,1.055), ncol=3, frameon=False,
               columnspacing=1.3, handletextpad=.3)
    top.text(0,1.145,"Each batch shows 12 solves in order", transform=top.transAxes, weight="bold")
    titles = ("Max worker compute (ms)", "Mean arrival gap (ms)",
              "Involuntary switches", "Cache misses / 1k updates")
    for ax,title in zip(bottom, titles, strict=True):
        ax.set_title(title, loc="left", color=INK, weight="bold", pad=26, fontsize=11)
        ax.set_xlabel("Wall time (ms)", labelpad=6)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.margins(y=.1)
    bottom[2].yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    fig.text(.04,.083, "Colored numbers show group medians. Compute uses the slowest worker (thread 1). "
             "The MPI gap averages each rank’s summed positive peer-entry delays.")
    fig.text(.04,.044, "Switches and PMU cache misses sum all eight threads. Wall time is the maximum across ranks. "
             "These associations alone cannot establish cause.")
    fig.savefig(output, dpi=140, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("survey", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.survey, args.output)
