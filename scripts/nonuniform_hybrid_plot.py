"""Plot the nonuniform hybrid campaign after checking CSVs against raw samples."""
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
from nonuniform_hybrid_report import CASES, LAYOUTS, SIZES, STEPS, read, tables
from nonuniform_plot import text

NAMES = {"serial": ("串行", MUTED), "omp": ("OpenMP", BLUE), "mpi": ("MPI", RUST),
         "h14": ("混合", TEAL), "h22": ("混合", TEAL), "h41": ("混合", TEAL)}
PARTS = (("compute", "计算", BLUE), ("barrier", "线程屏障", RUST),
         ("halo", "交换相邻行", TEAL), ("reduce", "异常归约", "#81569a"),
         ("agreement", "参数核对", "#eab14e"), ("setup", "组装与投影", "#a4c6de"),
         ("other", "其余", "#dde3e9"))


def panels(fig, values, width):
    top, bottom, left = .724, .227, .139
    pitch = (top-bottom)/len(CASES)
    ys = [top-(i+.5)*pitch for i in range(len(CASES))]
    text(fig, .024, .768, "入口", MUTED)
    text(fig, .122, .768, "进程 × 线程", MUTED, right=True)
    for case, y in zip(CASES, ys, strict=True):
        name, color = NAMES[case]
        ranks, threads = LAYOUTS[case]
        text(fig, .024, y, name, color, 12, True)
        text(fig, .122, y, f"{ranks} × {threads}", INK, 12, right=True)
    for col, n in enumerate(SIZES):
        x = left+.287*col
        text(fig, x, .826, f"{n+1} × {n+1} 节点", size=14, bold=True)
        ax = fig.add_axes([x, bottom, width, top-bottom])
        ax.set(yticks=[], ylim=(len(CASES)-.5, -.5))
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, colors=MUTED, labelsize=10, pad=6)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, lw=.85)
        ax.axhline(2.5, color=GRID, lw=1.2)
        yield ax, x, [values[n, case] for case in CASES], ys


def performance(directory, values):
    fig = plt.figure(figsize=(16.8, 8), facecolor="white")
    text(fig, .024, .938, f"Heat2D   /   非均匀网格推进 {STEPS} 步，四核如何分配？", size=21, bold=True)
    text(fig, .024, .879, "串行基准用 1 核，其余均用 4 核。每项含两批共 12 个配对区组、36 次正式计时。各列横轴刻度不同。", MUTED, 12)
    handles = [Line2D([], [], color=INK, marker=m, mew=1.5, ms=sz, ls="", label=label)
               for m, sz, label in (("o", 6, "中位数"), ("|", 11, "P90"))]
    fig.legend(handles=handles, ncol=2, frameon=False, loc="upper right", labelcolor=INK,
               bbox_to_anchor=(.976, .949), columnspacing=1.2, handlelength=1)
    for ax, x, rows, ys in panels(fig, values, .121):
        text(fig, x, .768, "耗时（ms）", MUTED)
        for dx, label in zip((.167, .215, .264), ("中位数", "P90", "加速比"), strict=True):
            text(fig, x+dx, .768, label, MUTED, right=True)
        high = max(r["p90_ms"] for r in rows)
        ax.set_xlim(0, 1.06*high)
        ax.xaxis.set_major_locator(MaxNLocator(4))
        for i, (row, y) in enumerate(zip(rows, ys, strict=True)):
            mid, tail = row["median_ms"], row["p90_ms"]
            color = NAMES[row["backend"]][1]
            ax.hlines(i, 0, mid, color=color, lw=3, alpha=.18)
            ax.hlines(i, mid, tail, color=color, lw=2)
            ax.plot(mid, i, "o", color=color, ms=7)
            ax.plot(tail, i, "|", color=INK, ms=12, mew=1.3)
            p = 3 if high < 10 else 2
            text(fig, x+.167, y, f"{mid:.{p}f}", color, 11, True, True)
            text(fig, x+.215, y, f"{tail:.{p}f}", INK, 11, right=True)
            text(fig, x+.264, y, f"{row['speedup']:.2f}×", MUTED, 11, right=True)
    text(fig, .024, .115, "加速比取同批、同区组、同轮次串行耗时与当前耗时之比的中位数。下三行均调用 MPI + OpenMP 混合入口。", MUTED)
    text(fig, .024, .063, "计时含组装与投影。多进程取最慢进程的推进时间，初值分发与结果汇集另计。", MUTED)
    fig.savefig(directory/"performance.png", dpi=145)
    plt.close(fig)


def breakdown(directory, values):
    fig = plt.figure(figsize=(16.8, 8), facecolor="white")
    text(fig, .024, .938, "Heat2D   /   非均匀网格的计算、通信与线程同步", size=21, bold=True)
    handles = [Patch(facecolor=c, label=s) for _, s, c in PARTS]
    fig.legend(handles=handles, ncol=len(handles), frameon=False, loc="center left",
               bbox_to_anchor=(.018, .879), labelcolor=INK, columnspacing=1.7, handlelength=1.3)
    for ax, x, rows, ys in panels(fig, values, .158):
        text(fig, x, .768, "推进时间占比（%）", MUTED)
        text(fig, x+.214, .768, "均值 ms", MUTED, right=True)
        text(fig, x+.264, .768, "团队等待", MUTED, right=True)
        ax.set(xlim=(0, 100), xticks=range(0, 101, 25))
        for i, (row, y) in enumerate(zip(rows, ys, strict=True)):
            start = 0.
            for k, _, color in PARTS:
                width = row[k+"_pct"]
                if width > 0:
                    ax.barh(i, width, .54, left=start, color=color)
                if width > 14:
                    ink = INK if k in ("other", "setup", "agreement") else "white"
                    ax.text(start+width/2, i, f"{width:.0f}%", va="center", ha="center",
                            fontsize=10, color=ink, weight="bold")
                start += width
            text(fig, x+.214, y, f"{row['mean_ms']:.3f}", INK, 11, right=True)
            wait = f"{row['team_wait_pct']:.1f}%" if row["backend"].startswith("h") else "—"
            text(fig, x+.264, y, wait, MUTED, 11, right=True)
    text(fig, .024, .127, "每项 12 次诊断。分段占比用各段均值除以推进均值。多进程按同轮最慢进程统计，交换和归约包含到达时间差。", MUTED)
    text(fig, .024, .079, "OpenMP 的计算与屏障取线程均值。混合入口按主线程分段，另列全队线程平均等待占推进时间的比例，含等待主线程的时间。", MUTED)
    text(fig, .024, .036, "团队等待与主线程分段有重叠，图中单独列出。横线表示该入口未采集此项。", MUTED, 10)
    fig.savefig(directory/"phases.png", dpi=145)
    plt.close(fig)


def main(directory):
    result = tables(read(directory/"samples.csv"))
    for name, rows in result.items():
        with (directory/(name+".csv")).open(newline="") as f:
            reader = csv.DictReader(f, strict=True)
            if (reader.fieldnames != list(rows[0])
                    or list(reader) != [{k: str(v) for k, v in row.items()} for row in rows]):
                raise ValueError(f"{name}.csv does not match samples.csv")
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    for name, plot in (("summary", performance), ("phases", breakdown)):
        plot(directory, {(r["n"], r["backend"]): r for r in result[name] if r["batch"] == "all"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    main(parser.parse_args().directory)
