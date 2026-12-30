"""Compare limited, receive-only and batched tests against each round's own poll baseline."""
import argparse
import csv
from itertools import product
from math import isfinite
from pathlib import Path

from batch_plot import font
from front_plot import GRID, INK, MUTED, RUST, TEAL
from mixed_progress_plot import CASES, CHANGE, TIMES, TITLES, percent
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

METHODS = {"limited": "每步至多一轮", "recv": "只检测接收", "some": "批量检测"}
MODES = ("blocking", "overlap", "poll", *METHODS)
SETUP = {"ranks": 4, "threads": 2, "steps": 96, "blocks": 36}


def read(source):
    data = {}
    with source.open(newline="") as f:
        reader = csv.DictReader(f, strict=True)
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not {"N", "layout", "mode", *TIMES}.issubset(fields):
            raise ValueError(f"invalid summary header in {source}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"bad column count on line {reader.line_num}")
            key = (int(row["N"]), row["layout"]), row["mode"]
            values = {k: float(row[k]) for k in TIMES}
            if (key in data or not all(isfinite(v) and v > 0 for v in values.values())
                    or values["median_ms"] > values["p90_ms"]
                    or any(k in row and int(row[k]) != v for k, v in SETUP.items())):
                raise ValueError(f"invalid or duplicate timing for {key} in {source}")
            data[key] = values
    if set(data) != set(product(CASES, MODES)):
        raise ValueError(f"expected four cases and six methods in {source}")
    return data


def compare(first, repeat, output):
    if len({p.resolve() for p in (first, repeat, output)}) != 3:
        raise ValueError("use two distinct summary files and a separate output path")
    rounds = (read(first), read(repeat))
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(16.5, 10.8), facecolor="white")

    def text(x, y, label, size=11, color=INK, bold=False, align="left"):
        fig.text(x, y, label, fontsize=size, color=color, weight="bold" if bold else "normal",
                 ha=align, va="center")

    def rule(y, start=.03):
        fig.add_artist(Line2D([start, .97], [y, y], color=GRID, lw=1, transform=fig.transFigure))

    text(.03, .951, "Heat2D    /    三种 MPI 轮询策略的耗时变化", 21, bold=True)
    text(.97, .951, "4 个 MPI 进程 × 每进程 2 个 OpenMP 线程", 13, align="right")
    text(.03, .903, "固定 8 核    ·    96 步    ·    每轮 36 个独立区组    ·    "
         "基线为同轮、同一网格和边界下逐个检测收发请求的 poll 版本", 12, MUTED)
    rule(.872)
    for x, label, color in ((.03, "耗时下降", TEAL), (.145, "耗时上升", RUST)):
        fig.add_artist(Rectangle((x, .825), .013, .02, color=color, transform=fig.transFigure))
        text(x+.02, .835, label, 11.5, color, True)
    text(.97, .835, "各项均按统计量之比计算变化，越低越好。颜色在 ±30% 处饱和。", 11, MUTED, align="right")

    top, height, gap = .702, .042, .011
    for x, title in ((.061, "每轴区间"), (.137, "边界"), (.225, "轮询策略")):
        text(x, .735, title, 11, MUTED, align="center")
    for j, left in enumerate((.286, .52, .754)):
        text(left, .778, TITLES[j], 14, bold=True)
        text(left+.216, .778, "常规运行" if j < 2 else "独立诊断", 10, MUTED, align="right")
        for col, title in enumerate(("首轮", "复测")):
            text(left+.108*(col+.5), .735, title, 11.5, align="center")

    for i, case in enumerate(CASES):
        n, layout = case
        y = top-i*(3*height+gap)
        if i:
            rule(y+gap/2, .03 if i == 2 else .103)
        if i % 2 == 0:
            text(.061, y-3*height-gap/2, str(n), 16, bold=True, align="center")
        text(.137, y-1.5*height, layout, 12, bold=True, align="center")
        for row, (mode, label) in enumerate(METHODS.items()):
            yc = y-height*(row+.5)
            text(.225, yc, label, 11, align="center")
            for j, left in enumerate((.286, .52, .754)):
                for col, data in enumerate(rounds):
                    metric = TIMES[j]
                    value = 100*(data[case, mode][metric]/data[case, "poll"][metric]-1)
                    color = CHANGE(.5+value/60)
                    lum = sum(c**2.2*w for c, w in zip(color, (.2126, .7152, .0722)))
                    xc = left+.108*(col+.5)
                    fig.add_artist(Rectangle((xc-.054, yc-height/2), .108, height,
                                             facecolor=color, edgecolor="white", lw=1.6,
                                             transform=fig.transFigure))
                    text(xc, yc, percent(value), 12, "white" if lum < .2 else INK, True, "center")
    rule(.141)
    text(.03, .108, "limited    每步至多一轮 MPI_Test", 11.5, bold=True)
    text(.350, .108, "recv    只用 MPI_Test 检测接收请求", 11.5, bold=True)
    text(.690, .108, "some    用 MPI_Testsome 批量检测", 11.5, bold=True)
    text(.03, .059, "MPI 用时包含投递、检测和最终等待。先对每个进程累计 96 步的调用时间，"
         "取其中最大值，再计算跨区组中位数。", 11, MUTED)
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
