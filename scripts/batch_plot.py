"""Plot six-case queue latency, throughput and additive wall-time components."""
import argparse
import csv
from math import isclose, isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

from batch_report import HEADER, LIFETIME, PHASES
from batch_run import BATCHES, CASES
from front_plot import BLUE, GRID, INK, MUTED, TEAL

PARTS = (("作业开销", BLUE, LIFETIME),
         ("准备与分发", "#91bbdb", ("prepare_ms",)),
         ("求解", TEAL, ("solve_ms",)),
         ("双层汇集", "#e89e44", ("gather_ms",)),
         ("读取与校验", "#8974ac", ("check_ms",)))


def load(directory):
    rows = {}
    with (directory/"summary.csv").open(newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != HEADER["summary"]:
            raise ValueError("unexpected summary header")
        for raw in reader:
            batch = int(raw["batch"])
            r = {k: float(v) for k, v in raw.items()}
            if (batch in rows or batch not in BATCHES
                    or int(raw["jobs"])*batch != CASES*int(raw["blocks"])
                    or not all(isfinite(v) and v > 0 for v in r.values())
                    or r["p90_ms"] < r["median_ms"]
                    or not isclose(r["median_ms"]*r["cases_per_s"], 1000*CASES, rel_tol=1e-7)
                    or not isclose(sum(r[k] for k in PHASES), r["mean_ms"], rel_tol=1e-7)):
                raise ValueError(f"invalid batch {batch}")
            rows[batch] = r
    if set(rows) != set(BATCHES) or len({r["blocks"] for r in rows.values()}) != 1:
        raise ValueError("expected balanced batches of 1, 2 and 6")
    return [rows[b] for b in BATCHES]


def font():
    for name in ("msyh.ttc", "msyhbd.ttc"):
        path = Path("/mnt/c/Windows/Fonts")/name
        if path.is_file():
            font_manager.fontManager.addfont(path)
    available = {f.name for f in font_manager.fontManager.ttflist}
    for family in ("Microsoft YaHei", "Noto Sans CJK SC", "Noto Sans CJK JP", "Source Han Sans SC"):
        if family in available:
            return family
    raise RuntimeError("Install Noto Sans CJK or mount the Windows Microsoft YaHei fonts")


def plot(directory, output):
    rows = load(directory)
    plt.rcParams["font.family"] = font()
    fig = plt.figure(figsize=(15, 9))

    def text(x, y, s, size=12, color=INK, right=False, bold=False):
        fig.text(x, y, s, fontsize=size, color=color, va="center",
                 ha="right" if right else "left", weight="bold" if bold else "normal")

    def panel(bottom, width, limit):
        ax = fig.add_axes([.188, bottom, width, .20])
        ax.set(xlim=(0, limit*1.05), ylim=(2.5, -.5), yticks=[])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, colors=MUTED, labelsize=10)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, lw=.8)
        for i, b in enumerate(BATCHES):
            text(.035, bottom+(.5+(2-i))*.20/3, f"每次 {b} 例", bold=True)
            text(.167, bottom+(.5+(2-i))*.20/3, f"启动 {CASES//b} 次", color=MUTED, right=True)
        return ax

    text(.035, .95, "Heat2D   /   批量求解如何影响六个算例的总耗时？", 22, bold=True)
    text(.035, .901, f"2048 × 2048 内点    /    每例 96 步    /    4 MPI 进程 × 2 OpenMP 线程    /    "
         f"每种方案 {int(rows[0]['blocks'])} 组    /    固定 CPU 布局", 12, MUTED)
    text(.035, .817, "01    端到端耗时与吞吐率", 16, bold=True)
    text(.965, .817, "吞吐率按 6 例除以总耗时中位数计算", 11, MUTED, True)
    ax = panel(.515, .392, max(r["p90_ms"] for r in rows))
    text(.188, .744, "圆点为中位数，竖线为 P90（ms）", 11, MUTED)
    for x, name in zip((.713, .816, .965), ("中位数（ms）", "P90（ms）", "吞吐率（例 / 秒）")):
        text(x, .744, name, 11, right=True, bold=True)
    for i, r in enumerate(rows):
        y = .515+(2.5-i)*.20/3
        mid, high = r["median_ms"], r["p90_ms"]
        ax.hlines(i, mid, high, color=BLUE, lw=3)
        ax.scatter(mid, i, s=80, color=BLUE, zorder=3)
        ax.plot(high, i, "|", color=INK, ms=12, mew=2)
        text(.713, y, f"{mid:.2f}", 13, right=True, bold=True)
        text(.816, y, f"{high:.2f}", 13, right=True)
        text(.965, y, f"{r['cases_per_s']:.2f}", 14, TEAL, True, True)

    text(.035, .425, "02    各阶段耗时的算术均值", 16, bold=True)
    text(.965, .425, "各段相加得到平均总耗时（ms）", 11, MUTED, True)
    ax = panel(.134, .638, max(r["mean_ms"] for r in rows))
    ax.legend(handles=[Patch(color=c, label=name) for name, c, _ in PARTS],
              ncol=5, loc="lower left", bbox_to_anchor=(0, 1.04), borderaxespad=0,
              frameon=False, fontsize=11, labelcolor=INK, handlelength=1.2)
    text(.965, .37, "均值（ms）", 11, right=True, bold=True)
    for i, r in enumerate(rows):
        left = 0
        for name, color, keys in PARTS:
            value = sum(r[k] for k in keys)
            ax.barh(i, value, left=left, height=.5, color=color)
            left += value
        text(.965, .134+(2.5-i)*.20/3, f"{left:.2f}", 13, right=True, bold=True)
    text(.035, .045, "作业开销包括启动、MPI 初始化、布局、MPI 终止和退出。每次都汇集并校验两个时间层，串行参考解提前生成。", 11, MUTED)
    fig.savefig(output, dpi=140, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
