"""Compare the two material layouts with the measured four-core runs."""
import argparse
import csv
from math import isclose, isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
from material_parallel_run import BACKENDS, LAYOUTS, SIZES
from material_parallel_report import summarize
from transient_plot import font

LABELS = {"serial": ("串行", BLUE), "omp": ("OpenMP", TEAL), "mpi": ("MPI", RUST)}
CAPTIONS = {
    "aligned": ("水平界面与中间切口重合", "上下两种材料分别由两个进程更新"),
    "crossing": ("竖直界面穿过三个切口", "每个进程都更新两种材料"),
}


def load(data):
    if (data/"samples.csv").is_file() and (data/"summary.csv").read_bytes() != summarize(data).encode():
        raise ValueError("the plotted summary differs from the underlying samples")
    values = {}
    with (data/"summary.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            key = int(row["n"]), row["layout"], row["backend"]
            median, p90, speedup = (float(row[k]) for k in ("median_ms", "p90_ms", "speedup"))
            count = int(row["samples"])
            if (key in values or not all(isfinite(x) for x in (median, p90, speedup))
                    or not 0 < median <= p90 or speedup <= 0 or count <= 0):
                raise ValueError(f"unexpected material measurement for {key}")
            if key[-1] == "serial" and speedup != 1:
                raise ValueError(f"invalid serial baseline for {key}")
            values[key] = median, p90, speedup, count
    if set(values) != {(n, layout, backend) for n in SIZES for layout in LAYOUTS for backend in BACKENDS}:
        raise ValueError("incomplete material benchmark matrix")
    for (n, layout, backend), (mid, _, speedup, _) in values.items():
        if not isclose(values[n, layout, "serial"][0]/mid, speedup, rel_tol=1e-9):
            raise ValueError(f"speedup does not match the serial median for {n} {layout} {backend}")
    counts = {v[-1] for v in values.values()}
    if len(counts) != 1:
        raise ValueError("inconsistent sample counts")
    return values, counts.pop()


def label(fig, x, y, text, color=INK, size=11, bold=False, align="left"):
    fig.text(x, y, text, color=color, weight="bold" if bold else "normal",
             ha=align, va="center", fontsize=size)


def layout_key(fig, left, layout):
    # Schematic in node-index space: the physical grid is stretched.
    ax = fig.add_axes((left, .765, .078, .095))
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()
    horizontal = layout == "aligned"
    ax.add_patch(Rectangle((0, 0), 1, 1, fc="#e1f0f9", ec="none"))
    ax.add_patch(Rectangle((0, .5) if horizontal else (.5, 0),
                           1 if horizontal else .5, .5 if horizontal else 1, fc="#fbe1ca", ec="none"))
    if horizontal:
        ax.axhline(.5, color=RUST, lw=2.7)
    else:
        ax.axvline(.5, color=RUST, lw=2.7)
    for y in (.25, .5, .75):
        ax.axhline(y, color=INK, lw=1.25, ls=(0, (3, 2)))
    ax.add_patch(Rectangle((0, 0), 1, 1, fill=False, ec=MUTED, lw=1.1))
    for x, y, text in ((.5 if horizontal else .25, .125, "k = 1"),
                       (.5 if horizontal else .75, .875, "k = 8")):
        ax.text(x, y, text, va="center", ha="center", fontsize=9.2, color=INK, weight="bold")
    title, subtitle = CAPTIONS[layout]
    label(fig, left+.092, .829, title, size=14.5, bold=True)
    label(fig, left+.092, .788, subtitle, MUTED, 11.5)


def draw(values, count, output):
    fig = plt.figure(figsize=(17, 10), facecolor="white")
    label(fig, .029, .95, "多材料热传导的并行性能", size=21, bold=True)
    label(fig, .971, .949, "Heat2D    /    OpenMP  与  MPI", BLUE, 13, True, "right")
    label(fig, .029, .901, f"显式推进 48 步    ·    串行 1 核    ·    OpenMP 4 线程    ·    MPI 4 进程"
          f"    ·    每组 {count} 次计时    ·    示意图中橙线为材料界面，虚线为 MPI 分区切口", MUTED, 12)

    span = .450
    speed_max = 1.05*max(v[2] for v in values.values())
    for col, layout in enumerate(LAYOUTS):
        left = .029+.492*col
        layout_key(fig, left, layout)
        label(fig, left, .724, "实现", MUTED, 10.7)
        label(fig, left+.15*span, .724, "总耗时 (ms)", MUTED, 10.7)
        label(fig, left+.55*span, .724, "中位数", MUTED, 10.7, align="right")
        label(fig, left+.68*span, .724, "P90", MUTED, 10.7, align="right")
        label(fig, left+.73*span, .724, "加速比", MUTED, 10.7)
        for group, n in enumerate(SIZES):
            top = .695-.188*group
            high = 1.055*max(v[1] for k, v in values.items() if k[0] == n)
            fig.add_artist(Rectangle((left, top-.033), span, .033, transform=fig.transFigure,
                                     facecolor="#edf4fa", edgecolor="none"))
            label(fig, left+.006, top-.0165, f"{n} × {n} 节点", BLUE, 11.6, True)
            # Each time axis shares its scale with the other layout for this size.
            time_ax = fig.add_axes((left+.15*span, top-.174, .265*span, .132))
            speed_ax = fig.add_axes((left+.73*span, top-.174, .165*span, .132))
            for ax, extent in ((time_ax, high), (speed_ax, speed_max)):
                ax.set(xlim=(0, extent), ylim=(2.5, -.5))
                ax.set_axis_off()
                ax.axvline(0, color=GRID, lw=1)
            speed_ax.axvline(1, color=MUTED, lw=1.1, ls=(0, (3, 2)), zorder=3)
            for i, backend in enumerate(BACKENDS):
                mid, p90, speed, _ = values[n, layout, backend]
                name, color = LABELS[backend]
                y = top-.064-i*.044
                label(fig, left, y, name, color, 11.2, True)
                time_ax.barh(i, mid, height=.40, color=color)
                time_ax.hlines(i, mid, p90, color=INK, lw=1.2)
                time_ax.plot(p90, i, "|", color=INK, markersize=9, mew=1.45)
                precision = 3 if high < 10 else 2
                label(fig, left+.55*span, y, f"{mid:.{precision}f}", color, 11, True, "right")
                label(fig, left+.68*span, y, f"{p90:.{precision}f}", INK, 10.8, align="right")
                speed_ax.barh(i, speed, height=.4, color=color, alpha=.85)
                label(fig, left+span, y, f"{speed:.2f}×", color, 11, True, "right")

    label(fig, .029, .087, "耗时条表示中位数，末端竖线标记 P90。同一网格的两种布局共用耗时刻度，不同网格分别缩放。"
          "加速比取同网格、同布局的串行与当前耗时中位数之比，虚线为 1 倍。", MUTED, 11)
    label(fig, .029, .044, "计时包含物性装配。MPI 还包含物性与温度场分发、切口交换和双层温度汇集，取各进程总耗时中的最大值。", MUTED, 11)
    fig.savefig(output, dpi=142, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    values, count = load(args.data)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temp:
        font(temp)
        draw(values, count, args.out)
