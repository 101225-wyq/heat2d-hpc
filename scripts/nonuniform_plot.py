"""Draw pooled, matched nonuniform benchmarks after validating the source data."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
from nonuniform_report import CASES, SIZES, STEPS, tables, read

BACKEND = {"serial": ("串行", BLUE), "omp": ("OpenMP", TEAL), "mpi": ("MPI", RUST)}
NAMES = {"base": "原版", "packed": "权重分列", "batch": "批量归约", "both": "两项叠加"}
PARTS = (("compute", "计算", BLUE), ("wait", "屏障或参数核对", "#ae5c25"),
         ("halo", "交换旧层", TEAL), ("reduce", "异常归约", "#81569a"),
         ("checkpoint", "备份", "#eab14e"), ("setup", "组装与投影", "#a4c6de"),
         ("other", "其余", "#dde3e9"))


def text(fig, x, y, s, color=INK, size=11, bold=False, right=False):
    fig.text(x, y, s, color=color, fontsize=size, weight="bold" if bold else "normal",
             va="center", ha="right" if right else "left")


def panels(fig, cases, values, *, phases=False):
    """Share row positions across the three sizes, reserving space for values."""
    top, bottom = .735, .208
    step = (top-bottom)/len(cases)
    for i, case in enumerate(cases):
        y = top-(i+.5)*step
        name, color = BACKEND[case[0]]
        if not i or case[0] != cases[i-1][0]:
            text(fig, .024, y, name, color, 12, True)
        text(fig, .094, y, NAMES[case[1]])
    for col, n in enumerate(SIZES):
        left = .166+.277*col
        width = .198 if phases else .115
        text(fig, left, .817, f"{n+1} × {n+1} 节点", size=14, bold=True)
        ax = fig.add_axes([left, bottom, width, top-bottom])
        ax.set(yticks=[], ylim=(len(cases)-.5, -.5))
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, colors=MUTED, labelsize=10, pad=5)
        ax.set_axisbelow(True)
        for i, case in enumerate(cases):
            if i and case[0] != cases[i-1][0]:
                ax.axhline(i-.5, color=GRID, lw=.9)
        rows = [values[(n,)+case] for case in cases]
        yield ax, left, rows, [top-(i+.5)*step for i in range(len(rows))]


def performance(directory, values):
    fig = plt.figure(figsize=(16.2, 8.2), facecolor="white")
    text(fig, .024, .935, f"Heat2D   /   非均匀网格推进 {STEPS} 步的耗时", size=21, bold=True)
    text(fig, .024, .879, "串行 1 核    ·    OpenMP 4 线程    ·    MPI 4 进程    ·    "
         "两批共 16 个配对区组，每项 48 轮无探针实测。三列时间轴刻度不同。", MUTED, 12)
    handles = [Line2D([], [], color=INK, marker=m, mew=1.5, ms=sz, ls="", label=label)
               for m, sz, label in [("o", 6, "中位数"), ("|", 11, "P90")]]
    fig.legend(handles=handles, ncol=2, frameon=False, loc="upper right", labelcolor=INK,
               bbox_to_anchor=(.974, .959), columnspacing=1.2, handlelength=1)
    for ax, left, rows, ys in panels(fig, CASES, values):
        text(fig, left, .765, "毫秒", MUTED)
        for dx, label in zip((.16, .206, .252), ("中位数", "P90", "加速比")):
            text(fig, left+dx, .765, label, MUTED, right=True)
        high = max(r["p90_ms"] for r in rows)
        ax.set_xlim(0, 1.05*high)
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.grid(axis="x", color=GRID, lw=.85)
        for i, (row, y) in enumerate(zip(rows, ys)):
            mid, top = row["median_ms"], row["p90_ms"]
            color = BACKEND[row["backend"]][1]
            ax.hlines(i, mid, top, color=color, lw=2)
            ax.plot(mid, i, "o", color=color, ms=7)
            ax.plot(top, i, "|", color=INK, ms=12, mew=1.3)
            precision = 3 if high < 10 else 2
            text(fig, left+.16, y, f"{mid:.{precision}f}", color, 10.5, True, True)
            text(fig, left+.206, y, f"{top:.{precision}f}", INK, 10.5, right=True)
            text(fig, left+.252, y, f"{row['speedup']:.2f}×", MUTED, 10.5, right=True)
    text(fig, .024, .103, "加速比按同区组、同轮次的串行耗时除以当前耗时，再取中位数。权重分列与两项叠加均对照权重分列的串行内核。", MUTED)
    text(fig, .024, .055, "仅计推进，含系数组装和边界投影。MPI 取最慢进程的推进时间，初值分发与结果汇集单列。", MUTED)
    fig.savefig(directory/"performance.png", dpi=145)
    plt.close(fig)


def breakdown(directory, values):
    fig = plt.figure(figsize=(16.2, 8.2), facecolor="white")
    text(fig, .024, .935, "Heat2D   /   计算、线程同步与进程通信各占多少时间？", size=21, bold=True)
    handles = [Patch(facecolor=c, label=s) for _, s, c in PARTS]
    fig.legend(handles=handles, ncol=len(handles), frameon=False, loc="center left",
               bbox_to_anchor=(.018, .872), labelcolor=INK, columnspacing=1.7, handlelength=1.3)
    for ax, left, rows, ys in panels(fig, CASES[2:], values, phases=True):
        text(fig, left, .765, "分段占比（%）", MUTED)
        text(fig, left+.250, .765, "均值（ms）", MUTED, right=True)
        ax.set(xlim=(0, 100), xticks=range(0, 101, 25))
        ax.grid(axis="x", color=GRID, lw=.8)
        for i, (row, y) in enumerate(zip(rows, ys)):
            start = 0.
            for name, _, color in PARTS:
                width = row[name+"_pct"]
                if width > 0:
                    ax.barh(i, width, .58, left=start, color=color)
                if width > 13:
                    ink = INK if name in ("other", "setup", "checkpoint") else "white"
                    ax.text(start+width/2, i, f"{width:.0f}%", va="center", ha="center",
                            fontsize=10, color=ink, weight="bold")
                start += width
            text(fig, left+.250, y, f"{row['mean_ms']:.3f}", INK, 11, right=True)
    text(fig, .024, .109, "每项 16 轮分段采样。占比为各段时间之和除以采样推进时间之和。橙色在 OpenMP 中表示线程屏障，在 MPI 中表示参数与坐标核对。", MUTED)
    text(fig, .024, .058, "OpenMP 的计算和屏障取线程平均。MPI 取同轮最慢进程的各段，交换与归约包含到达时间差。推进时间不含分发与汇集。", MUTED)
    fig.savefig(directory/"phases.png", dpi=145)
    plt.close(fig)


def main(directory):
    # Reject stale summary tables before plotting numbers from another run.
    result = tables(read(directory/"samples.csv"))
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    for name, plot in (("summary", performance), ("phases", breakdown)):
        with (directory/(name+".csv")).open(newline="") as f:
            if list(csv.DictReader(f)) != [{k: str(v) for k, v in r.items()} for r in result[name]]:
                raise ValueError(f"{name}.csv does not match samples.csv")
        plot(directory, {(r["n"], r["backend"], r["variant"]): r
                         for r in result[name] if r["batch"] == "all"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    main(parser.parse_args().directory)
