"""DRNR timing and independent wait diagnostics on the 256-interval mesh."""
import argparse
import csv
from itertools import product
from math import isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, TEAL
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

METHODS = {"blocking": "阻塞交换", "poll": "检测收发", "recv": "只检测接收",
           "staged": "分开等待收发", "direct": "主线程处理边缘", "shift": "另移四行给第二线程"}
SPLIT = ("staged", "direct", "shift")
TIMED = {"median_ms": "推进中位数", "p90_ms": "推进 P90"}
WAITS = {"recv_ms": "接收等待", "send_ms": "发送完成等待",
         "halo_ms": "Halo 屏障", "step_ms": "步末屏障"}
SETUP = {"ranks": 4, "threads": 2, "steps": 96}


def read(source):
    data = {}
    with source.open(newline="") as f:
        reader = csv.DictReader(f, strict=True)
        fields = reader.fieldnames or []
        required = {"N", "layout", "mode", "blocks", *TIMED, *WAITS}
        if len(fields) != len(set(fields)) or not required.issubset(fields):
            raise ValueError(f"invalid timing header in {source}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"bad column count at {source}:{reader.line_num}")
            mode = row["mode"]
            key = row["layout"], mode
            # The old combined wait cannot be decomposed from this summary.
            columns = (*TIMED, *WAITS) if mode in SPLIT else tuple(TIMED)
            t = {k: float(row[k]) for k in columns}
            if (key in data or int(row["N"]) != 256 or int(row["blocks"]) != 72
                    or any(k in row and int(row[k]) != v for k, v in SETUP.items())
                    or not all(isfinite(v) and v >= 0 for v in t.values())
                    or not 0 < t["median_ms"] <= t["p90_ms"]
                    or (mode in ("direct", "shift") and t["halo_ms"] != 0)):
                raise ValueError(f"invalid or duplicate timing for {key} in {source}")
            data[key] = t
    if set(data) != set(product(("DRNR", "RNDR"), METHODS)):
        raise ValueError(f"expected both wall layouts and six modes in {source}")
    return {m: data["DRNR", m] for m in METHODS}


def compare(first, repeat, output):
    if len({p.resolve() for p in (first, repeat, output)}) < 3:
        raise ValueError("use two distinct summary files and a separate figure")
    rounds = (read(first), read(repeat))
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(16, 10.6), facecolor="white")

    def text(x, y, s, size=11, color=INK, bold=False, align="left"):
        fig.text(x, y, s, fontsize=size, color=color, ha=align, va="center",
                 weight="bold" if bold else "normal")

    def rect(x, y, width, height, color):
        fig.add_artist(Rectangle((x, y-height/2), width, height, facecolor=color,
                                 edgecolor="none", transform=fig.transFigure))

    def rule(y):
        fig.add_artist(Line2D([.03, .97], [y, y], color=GRID, lw=1, transform=fig.transFigure))

    def panel(modes, metrics, top, pitch):
        # Each panel has one common zero-based scale across both runs,
        # including the small or zero wait times. No summing across ranks.
        maximum = max(batch[m][k] for batch in rounds for m in modes for k in metrics)
        width = .74/len(metrics)
        for j, title in enumerate(metrics.values()):
            text(.23+j*width, top, title, 12, INK, True)
        for i, mode in enumerate(modes):
            y = top-.052-i*pitch
            text(.03, y, mode, 12, INK, True)
            text(.105, y, METHODS[mode], 11, MUTED)
            for j, metric in enumerate(metrics):
                x = .23+j*width
                for run, (data, color) in enumerate(zip(rounds, (BLUE, TEAL))):
                    value = data[mode][metric]
                    mid = y+(1-2*run)*.011
                    rect(x, mid, width-.064, .012, "#edf2f6")
                    if value:
                        rect(x, mid, (width-.064)*value/maximum, .012, color)
                    label = "<0.001" if 0 < value < .0005 else f"{value:.3f}"
                    text(x+width-.012, mid, label, 10.5, color, True, "right")

    text(.03, .952, "Heat2D    /    DRNR 小网格的推进时间与等待开销", 21, INK, True)
    text(.97, .952, "每轴 256 个区间    ·    96 步", 13, INK, False, "right")
    text(.03, .905, "4 个 MPI 进程 × 每进程 2 个 OpenMP 线程    ·    每轮 72 个独立作业    ·    单位 ms", 12, MUTED)
    for x, name, color in ((.805, "首轮", BLUE), (.90, "复测", TEAL)):
        rect(x, .905, .021, .012, color)
        text(x+.028, .905, name, 12, color, True)
    rule(.874)
    text(.03, .834, "01    常规计时", 14, INK, True)
    panel(METHODS, TIMED, .834, .058)
    rule(.455)
    text(.03, .414, "02    独立诊断", 14, INK, True)
    panel(SPLIT, WAITS, .414, .070)
    rule(.171)
    text(.03, .132, "上下两图各用统一的零起点刻度。每个模式的上条为首轮，下条为复测。常规计时取单次作业中最慢进程的推进时间。", 11, MUTED)
    text(.03, .091, "诊断时每个线程累计 96 步。每个作业的收发等待取 4 个主线程的均值，屏障等待取 8 个线程的均值，图中给出跨作业中位数。", 11, MUTED)
    text(.03, .050, "direct 和 shift 移除了 Halo 屏障，保留步末屏障。不同线程的等待可能重叠，各项不能直接相加。", 11, MUTED)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("repeat", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        compare(args.first, args.repeat, args.output)
    except (OSError, csv.Error, ValueError, RuntimeError) as exc:
        parser.error(str(exc))
