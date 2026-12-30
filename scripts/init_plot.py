"""Compare end-to-end queue time and the cost of three initialization methods."""
import argparse
import csv
from math import isclose, isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from batch_plot import font
from batch_run import CASES
from front_plot import BLUE, GRID, INK, MUTED, TEAL

LABELS = {"scatter": "集中生成与分发", "local": "各进程本地生成", "factor": "本地复用正弦值"}
PARTS = (("alloc_ms", "分配", BLUE), ("generate_ms", "生成", TEAL),
         ("scatter_ms", "Scatterv", "#d98a2c"), ("wait_ms", "屏障", "#8974ac"))
PHASES = "prepare_ms solve_ms gather_ms check_ms lifetime_ms".split()
HEADER = ("mode blocks median_ms p90_ms cases_per_s mean_ms prepare_ms alloc_ms generate_ms "
          "scatter_ms wait_ms solve_ms gather_ms check_ms lifetime_ms").split()


def load(directory):
    rows = {}
    with (directory/"summary.csv").open(newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != HEADER:
            raise ValueError("unexpected initialization summary header")
        for raw in reader:
            name = raw["mode"]
            if None in raw or None in raw.values() or name in rows or name not in LABELS:
                raise ValueError("invalid method or incomplete row")
            r = {k: float(raw[k]) for k in HEADER[1:]}
            if (int(raw["blocks"]) <= 0 or not all(isfinite(x) and x >= 0 for x in r.values())
                    or r["p90_ms"] < r["median_ms"] or r["prepare_ms"] == 0
                    or (r["scatter_ms"] > 0) != (name == "scatter")
                    or not isclose(r["median_ms"]*r["cases_per_s"], 1000*CASES, rel_tol=1e-7)
                    or not isclose(sum(r[k] for k, _, _ in PARTS), r["prepare_ms"], rel_tol=1e-7)
                    or not isclose(sum(r[k] for k in PHASES), r["mean_ms"], rel_tol=1e-7)):
                raise ValueError(f"inconsistent initialization statistics for {name}")
            rows[name] = r
    if set(rows) != set(LABELS) or len({r["blocks"] for r in rows.values()}) != 1:
        raise ValueError("expected three methods with equal block counts")
    return [rows[name] for name in LABELS]


def plot(directory, output):
    rows = load(directory)
    plt.rcParams["font.family"] = font()
    fig = plt.figure(figsize=(15, 9))

    def text(x, y, label, size=12, color=INK, right=False, bold=False):
        fig.text(x, y, label, fontsize=size, color=color, va="center",
                 ha="right" if right else "left", weight="bold" if bold else "normal")

    def panel(bottom, width, limit):
        ax = fig.add_axes([.198, bottom, width, .20])
        ax.set(xlim=(0, limit*1.05), ylim=(2.5, -.5), yticks=[])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, colors=MUTED, labelsize=10)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, lw=.8)
        y = [bottom+(.5+(2-i))*.20/3 for i in range(3)]
        for level, (name, label) in zip(y, LABELS.items(), strict=True):
            text(.035, level, label, bold=True)
            text(.177, level, name, 11, MUTED, True)
        return ax, y

    text(.035, .95, "Heat2D   /   初值生成与分发如何影响六例总耗时？", 22, bold=True)
    text(.035, .901, f"2048 × 2048 内点    /    每例 96 步    /    4 MPI 进程 × 2 OpenMP 线程"
         f"    /    每次启动处理 6 例    /    每种方案 {int(rows[0]['blocks'])} 组", 12, MUTED)
    text(.035, .817, "01    端到端耗时与吞吐率", 16, bold=True)
    text(.965, .817, "吞吐率按 6 例除以总耗时中位数计算", 11, MUTED, True)
    ax, levels = panel(.515, .38, max(r["p90_ms"] for r in rows))
    text(.198, .744, "圆点为中位数，竖线为 P90（ms）", 11, MUTED)
    for x, label in zip((.713, .816, .965), ("中位数（ms）", "P90（ms）", "吞吐率（例 / 秒）")):
        text(x, .744, label, 11, right=True, bold=True)
    for i, (y, r) in enumerate(zip(levels, rows, strict=True)):
        mid, high = r["median_ms"], r["p90_ms"]
        ax.hlines(i, mid, high, color=BLUE, lw=3)
        ax.scatter(mid, i, s=80, color=BLUE, zorder=3)
        ax.plot(high, i, "|", color=INK, ms=12, mew=2)
        text(.713, y, f"{mid:.2f}", 13, right=True, bold=True)
        text(.816, y, f"{high:.2f}", 13, right=True)
        text(.965, y, f"{r['cases_per_s']:.2f}", 14, TEAL, True, True)

    text(.035, .425, "02    初值准备阶段的平均耗时", 16, bold=True)
    text(.965, .425, "每组先累计 6 例，再对所有组取算术均值（ms）", 11, MUTED, True)
    ax, levels = panel(.134, .267, max(r["prepare_ms"] for r in rows))
    text(.198, .365, "各项相加得到准备合计（ms）", 11, MUTED)
    cols = (.562, .650, .762, .845)
    for x, (_, label, color) in zip(cols, PARTS, strict=True):
        text(x, .365, "■  "+label, 11, color, True, True)
    text(.965, .365, "准备合计", 11, right=True, bold=True)
    for i, (y, r) in enumerate(zip(levels, rows, strict=True)):
        left = 0
        for x, (k, _, color) in zip(cols, PARTS, strict=True):
            ax.barh(i, r[k], left=left, height=.5, color=color)
            left += r[k]
            text(x, y, f"{r[k]:.2f}", 12, right=True)
        text(.965, y, f"{left:.2f}", 13, right=True, bold=True)
    text(.035, .045, "集中方案由进程 0 生成全场并调用 MPI_Scatterv。两种本地方案由各进程的 OpenMP 线程生成所辖行。屏障计入准备结束时的同步。", 11, MUTED)
    fig.savefig(output, dpi=140, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
