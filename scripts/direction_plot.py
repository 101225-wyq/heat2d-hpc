"""Compare iteration cost and elapsed time on grids clustered along one or both axes."""
import argparse
import csv
from math import ceil, floor, isclose, isfinite, log10
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL

RATIOS = (1, 4, 16, 64)
PANELS = {"仅 x 向加密": [(r, 1) for r in RATIOS],
          "仅 y 向加密": [(1, r) for r in RATIOS],
          "x、y 同倍加密": [(r, r) for r in RATIOS]}
METHODS = {"none": ("CG · 无预条件", RUST, "s", "--"),
           "jacobi": ("PCG · Jacobi", BLUE, "o", "-"),
           "line-x": ("PCG · x 向线预条件", TEAL, "^", "-."),
           "line-y": ("PCG · y 向线预条件", "#844997", "v", (0, (1.5, 1.4)))}


def load(path):
    groups = {point: {} for panel in PANELS.values() for point in panel}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            point = int(row["rx"]), int(row["ry"])
            if (int(row["nx"]), int(row["ny"])) != (24, 24) or point not in groups:
                continue
            method = row["method"]
            group = groups[point]
            if method not in METHODS or method in group:
                raise ValueError(f"unknown or duplicate method at {point}: {method}")
            values = [float(row[k]) for k in ("it_per_step", "total_ms", "p90_ms", "speedup")]
            if not all(isfinite(v) and v > 0 for v in values) or values[1] > values[2]:
                raise ValueError(f"invalid iteration or time data at {point}: {method}")
            group[method] = values

    for point, group in groups.items():
        if group.keys() != METHODS.keys():
            raise ValueError(f"incomplete comparison at {point}")
        baseline = group["jacobi"][1]
        for method, (_, total, _, speed) in group.items():
            if not isclose(speed, baseline/total, rel_tol=1e-5):
                raise ValueError(f"incorrect speedup at {point}: {method}")
    return groups


def scale(ax, values):
    low, high = min(values)/1.35, max(values)*1.28
    ticks = [factor*10.**i for i in range(floor(log10(low)), ceil(log10(high))+1)
             for factor in (1, 2, 5) if low <= factor*10.**i <= high]
    ax.set_yscale("log")
    ax.set_yticks(ticks, labels=[f"{v:g}" for v in ticks])
    ax.set_ylim(low, high)


def plot(folder):
    groups = load(folder/"summary.csv")
    plt.rcParams.update({"font.family": font(), "font.size": 11, "axes.labelcolor": MUTED,
                         "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.unicode_minus": False})
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.8), sharey="row", sharex=True)
    fig.subplots_adjust(left=.083, right=.97, bottom=.225, top=.795, wspace=.15, hspace=.18)
    fig.text(.031, .939, "Heat2D   /   网格加密方向与线预条件", fontsize=20, weight="bold")
    fig.text(.033, .883, "24 × 24 个区间，同组四种方案使用相同的时间步长。上排比较每步平均迭代次数，下排比较求解总耗时中位数。",
             fontsize=12, color=MUTED)
    for col, (title, points) in enumerate(PANELS.items()):
        axes[0, col].set_title(title, loc="left", fontsize=13, weight="bold", pad=14)
        for row in (0, 1):
            ax = axes[row, col]
            for spine in ax.spines.values():
                spine.set_visible(False)
            ax.set_axisbelow(True)
            ax.grid(axis="y", color=GRID, lw=.8)
            ax.tick_params(which="both", length=0, pad=7)
            ax.set_xscale("log", base=2)
            ax.margins(x=.065)
            for method, (label, color, marker, style) in METHODS.items():
                values = [groups[point][method][row] for point in points]
                ax.plot(RATIOS, values, label=label, color=color, marker=marker, ls=style,
                        lw=1.95, ms=7, markeredgewidth=.7, markeredgecolor="white")
        ax.set_xlabel("首段网格压缩倍数", labelpad=7)
        for x, method in ((.28, "line-x"), (.72, "line-y")):
            speed = groups[points[-1]][method][3]
            ax.text(x, -.49, f"{method[-1]} 线   {speed:.2f}×", color=METHODS[method][1],
                    ha="center", weight="bold", fontsize=12, transform=ax.transAxes)

    for i, title in enumerate(("每步平均迭代次数", "总耗时中位数（ms）")):
        axis = axes[i, 0]
        scale(axis, [v[i] for group in groups.values() for v in group.values()])
        axis.yaxis.set_minor_locator(NullLocator())
        axis.set_ylabel(title, labelpad=10)
    axes[1, 0].set_xticks(RATIOS, labels=list(map(str, RATIOS)))
    axes[1, 0].xaxis.set_minor_locator(NullLocator())
    fig.legend(*axes[0, 0].get_legend_handles_labels(), ncol=4, loc="upper right",
               bbox_to_anchor=(.975, .983), frameon=False, fontsize=10.5, handlelength=2.5,
               columnspacing=1.4)
    fig.text(.033, .035, "各列下方给出压缩 64 倍时的加速比（Jacobi 总耗时中位数 / 线预条件总耗时中位数）。大于 1 表示更快。横纵轴均为对数刻度。",
             fontsize=10.5, color=MUTED)
    fig.savefig(folder/"comparison.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    plot(parser.parse_args().folder)
