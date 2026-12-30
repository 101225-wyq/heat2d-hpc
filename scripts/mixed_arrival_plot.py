"""Compare uninstrumented advances and separately sampled outer-rank traces."""
import argparse
from math import isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, TEAL
from mixed_wave_plot import read
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

MODES = {"direct-i8-o0": "0 / 0", "direct-i8-o4": "4 / 4",
         "direct-i8-o8": "8 / 8", "direct-i8-o8-4": "8 / 4"}
BATCHES = (("first", "首批", BLUE, "o"), ("repeat", "复测", TEAL, "D"))
TIMES = ("median_ms", "p90_ms")
TRACE = ("observed_us", "main_us", "peer_us", "main_last_pct", "exposed_us")


def load(folder):
    times, traces = {}, {}
    for row in read(folder/"summary.csv", ("phase", "mode", "jobs", "solves", *TIMES, "max_error")):
        key = row["phase"], row["mode"]
        med, tail = (float(row[k]) for k in TIMES)
        if (key in times or not 0 < med <= tail or not isfinite(tail)
                or not 0 < int(row["jobs"]) <= int(row["solves"])
                or not 0 <= float(row["max_error"]) <= 1e-12):
            raise ValueError(f"invalid timing for {key}")
        times[key] = med, tail
    for row in read(folder/"timing.csv", ("phase", "mode", "rank", "samples", *TRACE)):
        key = row["phase"], row["mode"], int(row["rank"])
        values = tuple(float(row[k]) for k in TRACE)
        ready, main, peer, late, exposed = values
        if (key in traces or int(row["samples"]) <= 0 or not all(map(isfinite, values))
                or not 0 <= ready <= main or not 0 <= late <= 100 or exposed < 0):
            raise ValueError(f"invalid trace for {key}")
        # Both clocks start at the primary's step entry. The peer may start earlier.
        traces[key] = main - peer, ready, late
    expected = {(p, m) for p, *_ in BATCHES for m in MODES}
    if set(times) != expected or set(traces) != {(p, m, r) for p, m in expected for r in range(4)}:
        raise ValueError("expected both batches, all four assignments and all four ranks")
    return times, traces


def panel(fig, x, y, width, height, limits):
    ax = fig.add_axes([x, y, width, height])
    ax.set(xlim=limits, ylim=(3.5, -.5), yticks=range(4), yticklabels=list(MODES.values()))
    ax.spines[:].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=12, labelsize=11, colors=INK)
    ax.tick_params(axis="x", length=0, pad=6, labelsize=10, colors=MUTED)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.grid(axis="x", color=GRID, lw=.8)
    ax.axhspan(2.5, 3.5, color="#eaf4fc", zorder=-1)
    ax.get_yticklabels()[-1].set_weight("bold")
    return ax


def plot(folder, output):
    times, traces = load(folder)
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(14, 8.7))

    def label(x, y, text, size=11, color=INK, bold=False, align="left"):
        fig.text(x, y, text, fontsize=size, color=color, ha=align, va="center",
                 weight="bold" if bold else "normal")

    label(.04, .95, "外侧进程的行分配、接收完成与线程同步", 19, bold=True)
    label(.04, .90, "DRNR   /   257 × 257 节点   /   96 步   /   4 进程 × 2 线程   /   每次 576 次 MPI_Test", 11, MUTED)
    label(.04, .856, "行数按 rank 0 / rank 3 排列，内侧 rank 1、2 各移交 8 行，浅蓝底为预选方案。", 11, MUTED)
    handles = [Line2D([], [], color=c, marker=s, linestyle="none", ms=7, label=b)
               for _, b, c, s in BATCHES]
    fig.legend(handles=handles, loc="center right", bbox_to_anchor=(.965, .94),
               fontsize=12, ncol=2, frameon=False, labelcolor=INK, handletextpad=.3,
               columnspacing=1.3)

    label(.04, .789, "无探针计时", 14, bold=True)
    label(.178, .789, "每次推进取最慢进程的耗时，数值越小越快", 11, MUTED)
    for k, title in enumerate(("中位耗时", "P90")):
        x = .105 + .478*k
        label(x-.044, .731, "行数", 10, MUTED, align="center")
        label(x, .731, title+"  (ms)", 11, bold=True)
        values = [v[k] for v in times.values()]
        pad = max(.001, (max(values)-min(values))*.12)
        ax = panel(fig, x, .536, .245, .165, (min(values)-pad, max(values)+pad))
        for j, (_, batch, color, _) in enumerate(BATCHES):
            label(x+.286+j*.066, .731, batch, 10, color, True, "center")
        for i, mode in enumerate(MODES):
            points = [times[p, mode][k] for p, *_ in BATCHES]
            ax.plot(points, [i-.11, i+.11], color="#96aabc", lw=1.2)
            for j, (_, _, color, marker) in enumerate(BATCHES):
                ax.plot(points[j], i-.11+.22*j, marker, color=color, ms=6, zorder=3)
                label(x+.286+j*.066, .701-(i+.5)*.165/4, f"{points[j]:.4f}", 11, color,
                      align="center")

    label(.04, .438, "独立采样", 14, bold=True)
    label(.178, .438, "平均到达差 = 主线程到达屏障前的时刻 − 同伴到达时刻，正值表示主线程更晚", 11, MUTED)
    # Keep a shared, symmetric scale so a sign change is visible on either end.
    bound = max(.1, 1.12*max(abs(d) for (p,m,r),(d,_,_) in traces.items() if r in (0,3)))
    for k, rank in enumerate((0, 3)):
        x = .105 + .478*k
        label(x-.044, .378, "行数", 10, MUTED, align="center")
        label(x, .378, f"rank {rank}   平均到达差 (µs)", 11, bold=True)
        ax = panel(fig, x, .125, .181, .224, (-bound, bound))
        ax.axvline(0, color=INK, lw=1.1)
        cols = (.22, .292, .362)
        for dx, name in zip(cols, ("差 (µs)", "接收 (µs)", "主线程晚到")):
            label(x+dx, .378, name, 10, MUTED, align="center")
        for i, mode in enumerate(MODES):
            for j, (p, _, color, marker) in enumerate(BATCHES):
                y = i-.2+.4*j
                diff, ready, late = traces[p, mode, rank]
                ax.hlines(y, 0, diff, color=color, lw=2.1, alpha=.65)
                ax.plot(diff, y, marker, color=color, ms=6, zorder=3)
                for dx, value in zip(cols, (f"{diff:+.2f}", f"{ready:.2f}", f"{late:.1f}%")):
                    label(x+dx, .349-(y+.5)*.224/4, value, 10, color, align="center")

    label(.04, .051, "接收列给出从主线程进入时间步到首次确认全部接收完成的平均时长。主线程晚到列为该线程晚于同伴到达的采样比例。", 10, MUTED)
    fig.savefig(output, dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.folder, args.output)
