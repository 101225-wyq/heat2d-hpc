"""Show changes relative to blocking on the same mesh and wall layout."""
import argparse
import csv
from itertools import product
from math import isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

CASES = tuple(product((256, 1024), ("DDDD", "DRNR", "RNDR")))
MODES = ("blocking", "split", "overlap")
METRICS = ("median_ms", "p90_ms", "mpi_ms")
TITLES = ("推进耗时中位数", "推进耗时 P90", "MPI 调用耗时中位数")
ROWS = (0, 1, 2, 3.4, 4.4, 5.4)


def read(source):
    data, blocks = {}, set()
    with source.open(newline="") as f:
        reader = csv.DictReader(f, strict=True)
        required = {"N", "layout", "mode", "blocks", *METRICS}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError("missing mixed overlap timing columns")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"bad column count on line {reader.line_num}")
            key = (int(row["N"]), row["layout"]), row["mode"]
            values = tuple(float(row[k]) for k in METRICS)
            if (key in data or not all(isfinite(x) and x > 0 for x in values)
                    or values[1] < values[0] or int(row["blocks"]) <= 0
                    or any(k in row and int(row[k]) != count
                           for k, count in (("steps", 96), ("ranks", 4), ("threads", 2)))):
                raise ValueError(f"invalid or duplicate timing for {key}")
            blocks.add(int(row["blocks"]))
            data[key] = values
    if set(data) != set(product(CASES, MODES)) or len(blocks) != 1:
        raise ValueError("expected six cases, three methods and equal block counts")
    # Compare the reported statistics, not the median of paired ratios.
    changes = {(case, mode): tuple(100*(x/base-1)
                                   for x, base in zip(data[case, mode], data[case, "blocking"]))
               for case in CASES for mode in ("split", "overlap")}
    return changes, blocks.pop()


def percent(value):
    if value == 0:
        return "0%"
    if abs(value) < .05:
        return "升幅<0.1%" if value > 0 else "降幅<0.1%"
    return f"{value:+.1f}%".replace("-", "−")


def plot(source, output):
    if source.resolve() == output.resolve():
        raise ValueError("output would overwrite the timing summary")
    changes, blocks = read(source)
    values = [x for triple in changes.values() for x in triple]
    # Keep the same scale across all panels and leave space for the split markers.
    ticks = MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]).tick_values(
        min(-10, min(values)), max(10, max(values)))
    pad = (ticks[-1]-ticks[0])*.055
    better = sum(max(changes[c, "overlap"]) < 0 for c in CASES)

    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(16.8, 9.4), facecolor="white")

    def text(x, y, label, size=11, color=INK, bold=False, align="left"):
        fig.text(x, y, label, fontsize=size, color=color, weight="bold" if bold else "normal",
                 ha=align, va="center")

    def rule(y):
        fig.add_artist(Line2D([.03, .97], [y, y], color=GRID, lw=1, transform=fig.transFigure))

    text(.03, .947, "Heat2D    /    混合边界下的 MPI 通信与计算重叠", 21, bold=True)
    text(.97, .947, f"重叠版三项耗时均下降    {better} / 6 组", 15, TEAL if better else INK, True, "right")
    text(.03, .887, "4 个 MPI 进程 × 每进程 2 个 OpenMP 线程    ·    96 步    ·    "
         f"每种配置 {blocks} 个区组    ·    横轴为相对阻塞版（blocking）的耗时变化，单位为 %", 12, MUTED)
    rule(.851)
    text(.03, .807, "重叠版（overlap）先算内部行再等待", 12, bold=True)
    for x, label, color in ((.338, "耗时下降", TEAL), (.45, "耗时上升", RUST)):
        fig.add_artist(Line2D([x, x+.02], [.807, .807], lw=9, color=color,
                              solid_capstyle="butt", transform=fig.transFigure))
        text(x+.028, .807, label, 11, color, True)
    fig.add_artist(Line2D([.613], [.807], marker="D", ms=7, color=BLUE,
                          mfc="white", mew=1.6, transform=fig.transFigure))
    text(.63, .807, "对照版（split）投递后立即等待", 12, BLUE)
    text(.03, .739, "每轴区间", 11, MUTED)
    text(.127, .739, "边界", 11, MUTED, align="center")
    bottom, height = .238, .454

    def y_at(y):
        return bottom + height*(5.9-y)/6.4

    for y, (n, layout) in zip(ROWS, CASES):
        if layout == "DRNR":
            text(.03, y_at(y), str(n), 17, bold=True)
        text(.127, y_at(y), layout, 12, align="center")
    for index, left in enumerate((.174, .451, .728)):
        text(left, .739, TITLES[index], 14, bold=True)
        text(left+.245, .739, "独立诊断" if index == 2 else "常规运行", 10.5, MUTED, align="right")
        ax = fig.add_axes([left, bottom, .182, height])
        ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
        ax.set_xlim(ticks[0]-pad, ticks[-1]+pad)
        ax.set_ylim(5.9, -.5)
        ax.set_yticks([])
        ax.tick_params(length=0, pad=8, labelsize=10, colors=MUTED)
        ax.spines[:].set_visible(False)
        for t in ticks:
            ax.axvline(t, color=MUTED if t == 0 else GRID, lw=1.2 if t == 0 else .8, zorder=0)
        for y, case in zip(ROWS, CASES):
            change = changes[case, "overlap"][index]
            color = TEAL if change < 0 else RUST if change > 0 else MUTED
            ax.barh(y, change, height=.32, color=color)
            ax.plot(changes[case, "split"][index], y, "D", ms=7, color=BLUE, mfc="white", mew=1.6)
            text(left+.245, y_at(y), percent(change), 12, color, True, "right")

    rule(y_at(2.7))
    rule(.169)
    text(.03, .131, "右侧数字为重叠版相对阻塞版的变化，按各自统计量之比计算。"
         "边界按左、右、下、上排列，D 为恒温，N 为指定外法向梯度，R 为对流换热。", color=MUTED)
    text(.03, .089, "MPI 调用耗时取各进程主线程累计时间的最大值。"
         "阻塞版计入 Sendrecv，另两版计入收发请求的投递和 Waitall。", color=MUTED)
    text(.03, .047, "MPI 耗时包含等待邻居的时间，来自独立诊断，不能与推进耗时相加。", color=MUTED)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        plot(args.summary, args.output)
    except (OSError, csv.Error, ValueError, RuntimeError) as exc:
        parser.error(str(exc))
