"""Compare uninstrumented advances and the signed skew between adjacent sampled steps."""
import argparse
from math import isclose, isfinite
from pathlib import Path

from batch_plot import font
from front_plot import GRID, INK, MUTED, RUST, TEAL
from mixed_arrival_plot import BATCHES, TIMES
from mixed_handoff_run import MODES
from mixed_wave_plot import read
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

NAMES = ("OpenMP   8 / 8", "OpenMP   8 / 4", "PairGate   8 / 8", "PairGate   8 / 4")
PARTS = ("arrival_delta_us", "release_delta_us", "exit_delta_us", "gap_delta_us",
         "skew_us", "after_us", "observed_us")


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
    for row in read(folder/"transitions.csv", ("phase", "mode", "samples", *PARTS)):
        key = row["phase"], row["mode"]
        values = tuple(float(row[k]) for k in PARTS)
        skew, after, observed = values[4:]
        if (key in traces or int(row["samples"]) <= 0 or not all(map(isfinite, values))
                or min(skew, after) < 0 or not isclose(sum(values[:4]), skew, abs_tol=1e-8)
                or not isclose(skew + after, observed, abs_tol=1e-8)):
            raise ValueError(f"invalid transition for {key}")
        traces[key] = values
    expected = {(p, m) for p, *_ in BATCHES for m in MODES}
    if set(times) != expected or set(traces) != expected:
        raise ValueError("expected both batches and all four gate / assignment combinations")
    return times, traces


def plot(folder, output):
    times, traces = load(folder)
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(14, 9))

    def label(x, y, text, size=11, color=INK, bold=False, align="left"):
        fig.text(x, y, text, fontsize=size, color=color, ha=align, va="center",
                 weight="bold" if bold else "normal")

    label(.04, .95, "步末同步如何影响下一步的起步时间？", 19, bold=True)
    label(.04, .90, "DRNR   /   257 × 257 节点   /   96 步   /   4 进程 × 2 线程   /   每次推进 576 次 MPI_Test", 11, MUTED)
    label(.04, .86, "同步方式右侧为 rank 0 / rank 3 移交的行数，内侧 rank 1、2 各移交 8 行。", 11, MUTED)
    handles = [Line2D([], [], color=c, marker=s, linestyle="none", ms=7, label=b)
               for _, b, c, s in BATCHES]
    fig.legend(handles=handles, loc="center right", bbox_to_anchor=(.965, .94),
               fontsize=12, ncol=2, frameon=False, labelcolor=INK, handletextpad=.3,
               columnspacing=1.3)

    label(.04, .800, "无探针计时", 14, bold=True)
    label(.178, .800, "每次推进取最慢进程的耗时，数值越小越快", 11, MUTED)
    for k, title in enumerate(("中位耗时", "P90")):
        x = .159 + .477*k
        label(x, .745, title+"  (ms)", 11, bold=True)
        values = [v[k] for v in times.values()]
        pad = max(.001, (max(values)-min(values))*.12)
        ax = fig.add_axes([x, .541, .176, .18])
        ax.set(xlim=(min(values)-pad, max(values)+pad), ylim=(3.5, -.5),
               yticks=range(4), yticklabels=NAMES)
        ax.spines[:].set_visible(False)
        ax.tick_params(axis="y", length=0, pad=11, labelsize=11, colors=INK)
        ax.tick_params(axis="x", length=0, pad=6, labelsize=10, colors=MUTED)
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.grid(axis="x", color=GRID, lw=.8)
        ax.axhline(1.5, color=GRID, lw=1)
        for j, (_, batch, color, _) in enumerate(BATCHES):
            label(x+.225+j*.07, .745, batch, 10, color, True, "center")
        for i, mode in enumerate(MODES):
            points = [times[p, mode][k] for p, *_ in BATCHES]
            ax.plot(points, [i-.11, i+.11], color="#96aabc", lw=1.2)
            for j, (_, _, color, marker) in enumerate(BATCHES):
                ax.plot(points[j], i-.11+.22*j, marker, color=color, ms=6, zorder=3)
                label(x+.225+j*.07, .721-(i+.5)*.18/4, f"{points[j]:.4f}", 11, color,
                      align="center")

    label(.04, .452, "相邻步采样", 14, bold=True)
    label(.178, .452, "本步起步差 = 最晚起步的主线程时刻 − 全体线程中最早的起步时刻。下表为各对相邻步的均值 (µs)。", 11, MUTED)
    titles = ("上步到达时差", "首次退出耗时差", "额外退出耗时差", "跨步耗时差", "起步差", "后续耗时", "最晚收齐")
    cols = (.271, .387, .515, .632, .734, .828, .923)
    for x, title in zip(cols, titles):
        label(x, .401, title, 10, INK, True, "center")
    for i, mode in enumerate(MODES):
        cy = .348 - .070*i
        label(.04, cy, NAMES[i])
        if i:
            fig.add_artist(Line2D([.04, .96], [cy+.035]*2, color=GRID, lw=1))
        for j, (phase, batch, color, _) in enumerate(BATCHES):
            y = cy + (.016 if j == 0 else -.016)
            label(.172, y, batch, 10, color, True)
            for k, (x, value) in enumerate(zip(cols, traces[phase, mode])):
                if k < 4:
                    label(x, y, f"{value:+.3f}", 10, RUST if value > 0 else TEAL, align="center")
                else:
                    label(x, y, f"{value:.3f}", 10, INK, k != 5, "center")

    label(.04, .070, "前四列相加得到起步差。上步到达取各自进程两线程较晚到达屏障的时刻，再依次计至首个线程退出、所选线程退出和本步起步。", 10, MUTED)
    label(.04, .035, "起步差加后续耗时，得到从最早起步到全体进程首次确认收齐的时长。该时长包含计算和通信，无法直接推断网络到包时刻。", 10, MUTED)
    fig.savefig(output, dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.folder, args.output)
