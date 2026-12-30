"""Plot 96-step hybrid timings alongside separate MPI and thread diagnostics."""
import argparse
import csv
from itertools import product
from math import isfinite
from pathlib import Path

from batch_plot import font
from front_plot import GRID, INK, MUTED
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

SIZES = (256, 1024)
LAYOUTS = ("DDDD", "NNNN", "RRRR", "DRNR", "RNDR")
TEAMS = ((1, 8), (2, 4), (4, 2), (8, 1))
HEADER = ("N steps layout ranks threads blocks median_ms p90_ms transfer_ms ratio_1x8 "
          "ratio_dddd exchange_ms halo_wait_ms step_wait_ms imbalance rank_imbalance "
          "profile_ratio max_current max_previous").split()
PANELS = (
    ("推进耗时中位数  /  ms", "未插桩", ("#edf7fc", "#7ab5d8", "#104f83")),
    ("Halo 交换耗时  /  ms", "诊断", ("#fff5e5", "#f0b575", "#a13f10")),
    ("最大计算耗时高于均值  /  %", "诊断", ("#f6f1fc", "#b8a0d7", "#57368b")),
)


def read(source):
    data = {}
    with source.open(newline="") as f:
        reader = csv.DictReader(f, strict=True)
        if reader.fieldnames != HEADER:
            raise ValueError("unexpected mixed hybrid summary header")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"invalid column count on line {reader.line_num}")
            key = int(row["N"]), row["layout"], (int(row["ranks"]), int(row["threads"]))
            values = {k: float(row[k]) for k in HEADER[6:]}
            if (key in data or int(row["steps"]) != 96 or int(row["blocks"]) != 12
                    or not all(isfinite(v) and v >= 0 for v in values.values())
                    or not 0 < values["median_ms"] <= values["p90_ms"]
                    or not 1 <= values["imbalance"] <= 8
                    or max(values["max_current"], values["max_previous"]) > 1e-12):
                raise ValueError(f"invalid or duplicate hybrid result {key}")
            data[key] = (values["median_ms"], values["exchange_ms"],
                         100*(values["imbalance"]-1))
    if set(data) != set(product(SIZES, LAYOUTS, TEAMS)):
        raise ValueError("expected all 40 size, wall and rank/thread combinations")
    return data


def panel(ax, data, n, metric):
    values = [[data[n, layout, team][metric] for team in TEAMS] for layout in LAYOUTS]
    palette = LinearSegmentedColormap.from_list("panel", PANELS[metric][2])
    image = ax.imshow(values, cmap=palette, aspect="auto", interpolation="nearest")
    ax.set_xticks(range(len(TEAMS)), [f"{r} × {t}" for r, t in TEAMS])
    ax.set_yticks(range(len(LAYOUTS)), LAYOUTS)
    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=7, colors=INK, labelsize=11)
    ax.spines[:].set_visible(False)
    for x in range(1, len(TEAMS)):
        ax.axvline(x-.5, color="white", lw=2)
    for y, row in enumerate(values):
        if y:
            ax.axhline(y-.5, color="white", lw=2)
        for x, value in enumerate(row):
            # The minimum of each layout uses unrounded, uninstrumented timings.
            best = metric == 0 and value == min(row)
            # Choose foreground by actual cell brightness across all three palettes.
            red, green, blue, _ = palette(image.norm(value))
            light = .2126*red**2.2 + .7152*green**2.2 + .0722*blue**2.2
            color = "white" if light < .20 else "#081a2b"
            if best:
                ax.add_patch(Rectangle((x-.468, y-.416), .936, .832, fill=False,
                                       lw=1.7, edgecolor=color))
            label = f"{value:.2f}" if metric == 2 or value >= 10 else f"{value:.3f}"
            if value and float(label) == 0:
                label = "<0.01" if metric == 2 else "<0.001"
            ax.text(x, y, label, color=color, fontsize=12, ha="center", va="center",
                    weight="bold" if best else "normal")


def plot(source, output):
    if source.resolve() == output.resolve():
        raise ValueError("output would overwrite the source summary")
    data = read(source)
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(16.4, 9.2), facecolor="white")

    def text(x, y, label, size=11, color=INK, bold=False, align="left"):
        fig.text(x, y, label, size=size, color=color, weight="bold" if bold else "normal",
                 ha=align, va="center")

    text(.03, .947, "Heat2D    /    8 核混合并行的推进耗时与负载差异", 21, bold=True)
    text(.97, .947, "MPI 进程数 × 每进程 OpenMP 线程数", 13, align="right")
    text(.03, .887, "96 步    ·    每种配置 12 个区组    ·    方框标出该行推进耗时最短的配置"
         "    ·    各图独立着色，同图内颜色越深，数值越大", 11.5, MUTED)

    for col, ((title, mode, colors), left) in enumerate(zip(PANELS, (.133, .432, .731))):
        text(left, .807, title, 14, colors[-1], True)
        text(left+.237, .807, mode, 11, MUTED, align="right")
        for n, bottom in zip(SIZES, (.512, .183)):
            if col == 0:
                text(.03, bottom+.14, str(n), 17, bold=True)
                text(.03, bottom+.102, "区间 / 轴", 10, MUTED)
            panel(fig.add_axes([left, bottom, .237, .237]), data, n, col)

    for y in (.854, .143):
        fig.add_artist(Line2D([.03, .97], [y, y], color=GRID, lw=1, transform=fig.transFigure))
    text(.03, .106, "边界顺序为左、右、下、上。D 为恒温，N 为指定外法向梯度，R 为对流换热。"
         "右两列来自单独的诊断运行，耗时不能与左列相加。", color=MUTED)
    text(.03, .058, "Halo 取各进程主线程累计 Sendrecv 耗时的最大值，含等待邻居的时间。"
         "1 × 8 无跨进程邻居。右图按全部 8 个线程的累计计算时间统计，8 × 1 包含各进程主线程。", color=MUTED)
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
