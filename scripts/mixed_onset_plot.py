"""Plot independent timing batches and 16-step windows of primary start spread."""
import argparse
from math import isfinite
from pathlib import Path

from batch_plot import font
from front_plot import GRID, INK, MUTED, RUST, TEAL
from mixed_arrival_plot import BATCHES, TIMES
from mixed_onset_run import MODES, PHASES
from mixed_wave_plot import read
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

NAMES = ("原顺序", "内侧优先", "外侧优先", "反向")
GROUPS = (("left", "首步已高", "#92aabe"), ("clear", "始终未越线", TEAL),
          ("cross", "窗口内首次越线", RUST))
WINDOWS, LIMIT = 96, 20


def load(folder):
    times, counts = {}, {}
    for row in read(folder/"summary.csv", ("phase", "mode", "jobs", "solves", *TIMES, "max_error")):
        key = row["phase"], row["mode"]
        med, tail = (float(row[k]) for k in TIMES)
        if (key in times or not 0 < med <= tail or not isfinite(tail)
                or not 0 < int(row["jobs"]) <= int(row["solves"])
                or not 0 <= float(row["max_error"]) <= 1e-12):
            raise ValueError(f"invalid timing for {key}")
        times[key] = med, tail
    fields = [name for name, *_ in GROUPS]
    for row in read(folder/"onsets.csv", ("phase", "mode", "threshold_us", "windows", *fields)):
        if float(row["threshold_us"]) != LIMIT:
            continue
        key = row["phase"], row["mode"]
        values = tuple(int(row[k]) for k in fields)
        if (key in counts or int(row["windows"]) != WINDOWS or min(values)<0
                or sum(values) != WINDOWS):
            raise ValueError(f"invalid onset counts for {key}")
        counts[key] = values
    expected = {(p,m) for p in PHASES for m in MODES}
    if set(times) != expected or set(counts) != expected:
        raise ValueError("expected both batches and all four send orders")
    return times, counts


def plot(folder, output):
    times, counts = load(folder)
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(14, 9.5))

    def label(x, y, text, size=11, color=INK, bold=False, align="left"):
        fig.text(x, y, text, fontsize=size, color=color, ha=align, va="center",
                 weight="bold" if bold else "normal")

    label(.04, .95, "先发给哪个邻居，会影响下一步的起步时间吗？", 18, bold=True)
    label(.04, .901, "DRNR   /   257 × 257 节点   /   96 步   /   4 进程 × 2 线程   /   各移交 8 行   /   PairGate   /   K = 16", 11, MUTED)
    label(.04, .862, "仅调整 rank 1、2 的发送顺序。原顺序先发给较小编号，反向先发给较大编号，内侧优先互发，外侧优先发给两端。", 11, MUTED)
    handles = [Line2D([], [], color=c, marker=s, linestyle="none", ms=7, label=b)
               for _, b, c, s in BATCHES]
    fig.legend(handles=handles, loc="center right", bbox_to_anchor=(.965, .94),
               fontsize=12, ncol=2, frameon=False, labelcolor=INK, handletextpad=.3,
               columnspacing=1.3)
    label(.04, .805, "无探针计时", 14, bold=True)
    label(.175, .805, "取各进程推进耗时的最大值，数值越小越快", 11, MUTED)
    for k, title in enumerate(("中位耗时", "P90")):
        x = .138 + .476*k
        label(x, .755, title+"  (ms)", 11, bold=True)
        values = [v[k] for v in times.values()]
        pad = max(.001, (max(values)-min(values))*.12)
        ax = fig.add_axes([x, .559, .195, .17])
        ax.set(xlim=(min(values)-pad, max(values)+pad), ylim=(3.5, -.5),
               yticks=range(4), yticklabels=NAMES)
        ax.spines[:].set_visible(False)
        ax.tick_params(axis="y", length=0, pad=12, labelsize=11, colors=INK)
        ax.tick_params(axis="x", length=0, pad=6, labelsize=10, colors=MUTED)
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.grid(axis="x", color=GRID, lw=.8)
        for j, (_, batch, color, _) in enumerate(BATCHES):
            label(x+.245+j*.07, .755, batch, 10, color, True, "center")
        for i, mode in enumerate(MODES):
            points = [times[p, mode][k] for p, *_ in BATCHES]
            ax.plot(points, [i-.11, i+.11], color="#96aabc", lw=1.2)
            for j, (_, _, color, marker) in enumerate(BATCHES):
                ax.plot(points[j], i-.11+.22*j, marker, color=color, ms=6, zorder=3)
                label(x+.245+j*.07, .729-(i+.5)*.17/4, f"{points[j]:.4f}", 11, color,
                      align="center")

    label(.04, .462, "连续 16 步采样", 14, bold=True)
    label(.217, .462, "每批每种顺序 96 个窗口，按四个主线程的起步时间极差分类。右侧为窗口数。", 11, MUTED)
    ax = fig.add_axes([.184,.119,.454,.296])
    ax.set(xlim=(0, WINDOWS), ylim=(7.5,-.5))
    ax.set_axis_off()
    for k, (_, group, color) in enumerate(GROUPS):
        label((.704,.793,.902)[k], .427, group, 10, color if k else MUTED, True, "center")
    for i, mode in enumerate(MODES):
        label(.04, .415-(2*i+1)*.296/8, NAMES[i], 11)
        for j,(phase, batch, color, _) in enumerate(BATCHES):
            row = 2*i+j
            y = .415-(row+.5)*.296/8
            label(.151, y, batch, 10, color, True, "center")
            left = 0
            for k, (value, (_, _, fill)) in enumerate(zip(counts[phase,mode], GROUPS, strict=True)):
                ax.barh(row, value, left=left, height=.66, color=fill)
                left += value
                label((.704,.793,.902)[k], y, str(value), 11, fill if k else MUTED, k==2, "center")
        if i:
            y = .415-2*i*.296/8
            fig.add_artist(Line2D([.04, .96], [y,y], color=GRID, lw=.8))
    label(.04, .078, "阈值为 20 µs。首步已达阈值的窗口单列为左截断。只有首步低于阈值、随后首次达到或超过阈值，才计入窗口内首次越线。", 10, MUTED)
    label(.04, .041, "起步极差等于同一步四个主线程最晚与最早起步的时刻之差。窗口分类来自独立诊断作业，不能直接换算为推进耗时。", 10, MUTED)
    fig.savefig(output, dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("filename", type=Path)
    args = parser.parse_args()
    plot(args.folder,args.filename)
