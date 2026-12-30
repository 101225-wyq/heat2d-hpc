"""DRNR timing with and without step tracing, plus a four-step primary-thread timeline."""
import argparse
import csv
from math import isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, TEAL
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

MODES = ("direct", "direct-compact")
METRICS = ("median_ms", "p90_ms", "trace_median_ms")
MARKS = ("begin_ns posted_ns ready_ns received_ns edges_ns sent_ns arrive_ns leave_ns").split()
PEER = ("peer_begin_ns", "peer_arrive_ns", "peer_leave_ns")
PHASES = (("收发投递", BLUE), ("独立计算含轮询", "#96c5e5"), ("接收等待", "#ef963d"),
          ("切口计算与剩余发送等待", "#9679b4"), ("步末屏障", TEAL))


def read(path, fields):
    with path.open(newline="") as f:
        reader = csv.DictReader(f, strict=True)
        header = reader.fieldnames or []
        if len(header) != len(set(header)) or not set(fields) <= set(header):
            raise ValueError(f"invalid column names in {path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"wrong column count in {path} line {reader.line_num}")
            yield row


def summary(path):
    data = {}
    for row in read(path, ("mode", *METRICS)):
        mode = row["mode"]
        times = tuple(float(row[k]) for k in METRICS)
        if (mode in data or mode not in MODES or times[1] < times[0]
                or not all(t > 0 and isfinite(t) for t in times)):
            raise ValueError(f"invalid timing for {mode} in {path}")
        data[mode] = times
    if len(data) != 2:
        raise ValueError(f"expected direct and direct-compact in {path}")
    return data


def example(path):
    events, jobs = {}, set()
    for row in read(path, ("mode", "job", "slot", "rank", "step", *MARKS, *PEER, "test_ns")):
        jobs.add((int(row["job"]), int(row["slot"])))
        key = int(row["rank"]), int(row["step"])
        primary = tuple(int(row[f]) for f in MARKS)
        peer = tuple(int(row[f]) for f in PEER)
        if (key in events or row["mode"] != "direct" or key[0] not in range(4)
                or not 1 <= key[1] <= 96 or tuple(sorted(primary)) != primary
                or tuple(sorted(peer)) != peer or primary[-1] <= primary[0]
                or max(primary[-2], peer[-2]) > min(primary[-1], peer[-1])
                or not 0 <= int(row["test_ns"]) <= primary[2]-primary[1]):
            raise ValueError(f"invalid step trace {key}")
        events[key] = primary
    steps = sorted({s for _, s in events})
    if (len(jobs) != 1 or min(next(iter(jobs))) < 1 or len(events) != 16
            or len(steps) != 4 or steps[3]-steps[0] != 3):
        raise ValueError("expected four ranks and four consecutive steps in one direct trial")
    for (rank, step), marks in events.items():
        if step > steps[0] and events[rank, step-1][-1] > marks[0]:
            raise ValueError("overlapping steps")
        if any(events[p, step][0] > marks[3] for p in range(4) if abs(p-rank) == 1):
            raise ValueError("receive completed before adjacent rank entered this step")
    return jobs.pop(), steps, events


def timings(ax, data, limit):
    ax.set(xlim=(0, limit), ylim=(-.5, 2.7))
    ax.axis("off")

    def label(x, y, value, color=MUTED, bold=False):
        ax.text(x*limit, y, value, size=11, color=color, weight="bold" if bold else "normal",
                ha="center", va="center")

    label(-.27, 2.35, "推进时间  /  ms", INK, True)
    label(1.21, 2.35, "direct", BLUE, True)
    label(1.59, 2.35, "direct-compact", TEAL, True)
    label(2.03, 2.35, "变化", INK, True)
    for i, name in enumerate(("常规中位数", "常规 P90", "追踪中位数")):
        a, b = (data[m][i] for m in MODES)
        y = 1.6-.8*i
        label(-.27, y, name, INK)
        ax.hlines([y+.12, y-.12], 0, limit, color="#ebf1f6", lw=5)
        ax.hlines([y+.12, y-.12], 0, [a, b], color=[BLUE, TEAL], lw=5)
        label(1.21, y, f"{a:.3f}", BLUE, True)
        label(1.59, y, f"{b:.3f}", TEAL, True)
        label(2.03, y, f"{100*(b/a-1):+.2f}%", INK)


def timeline(ax, steps, events):
    start = min(t[0] for t in events.values())
    span = (max(t[-1] for t in events.values())-start)/1000
    ax.set(xlim=(-.012*span, 1.012*span), ylim=(3.48, -.68), yticks=range(4),
           yticklabels=[f"rank  {r}" for r in range(4)])
    ax.grid(axis="x", color=GRID, lw=.8)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, labelsize=11, pad=8, colors=INK)
    ax.set_xlabel("距所示最早主线程开始时刻  /  µs", color=MUTED, size=11, labelpad=8)
    for rank in range(4):
        centers = []
        for step in steps:
            marks = events[rank, step]
            cuts = [(marks[i]-start)/1000 for i in (0, 1, 2, 3, 6, 7)]
            centers.append((cuts[0]+cuts[-1])/2)
            for a, b, (_, color) in zip(cuts, cuts[1:], PHASES):
                ax.barh(rank, b-a, left=a, height=.39, color=color)
            ax.vlines(cuts[0], rank-.24, rank+.24, color=INK, lw=.9)
            latest = max(events[p, step][0] for p in range(4) if abs(p-rank) == 1)
            if latest-marks[2] >= 1000:
                ax.hlines(rank+.265, cuts[2], (latest-start)/1000, color=INK, lw=3)
        # Space labels even when one long wait compresses the other steps.
        x = -.03*span
        for i, center in enumerate(centers):
            x = min(max(x+.036*span, center), span*(.994-(3-i)*.036))
            ax.annotate(str(steps[i]), (center, rank-.205), xytext=(x, rank-.45),
                        ha="center", va="center", size=10, color=INK,
                        arrowprops=dict(arrowstyle="-", color=MUTED, lw=.7, shrinkA=1, shrinkB=0))


def plot(source, output):
    if output.suffix.lower() != ".png":
        raise ValueError("use a PNG output")
    phases = [summary(source/phase/"summary.csv") for phase in ("first", "repeat")]
    (job, slot), steps, events = example(source/"example.csv")
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(16, 10), facecolor="white")

    def text(x, y, words, size=11.5, color=MUTED, bold=False, ha="left"):
        fig.text(x, y, words, fontsize=size, color=color, ha=ha, va="center",
                 weight="bold" if bold else "normal")

    text(.035, .952, "Heat2D    /    相邻进程何时开始等待？", 20, INK, True)
    text(.965, .952, "DRNR    ·    256 × 256 个区间    ·    96 步    ·    4 个进程 × 2 个线程", 12, INK, True, "right")
    text(.035, .9, "固定 CPU 绑定与 direct 通信策略。direct-compact 分开处理上下壁面的角点和中段。追踪会引入计时和写入开销，性能比较使用常规推进时间。")
    for y in (.87, .57, .125):
        fig.add_artist(Line2D([.035, .965], [y, y], color=GRID, lw=1, transform=fig.transFigure))
    limit = max(max(t) for data in phases for t in data.values())
    for i, data in enumerate(phases):
        text(.035+i*.48, .834, ("首轮", "复测")[i], 14, INK, True)
        timings(fig.add_axes([.12+i*.48, .595, .16, .21]), data, limit)

    text(.035, .535, "四个 MPI 主线程的时间线", 14, INK, True)
    text(.965, .535, f"复测 direct    /    作业 {job}    ·    作业内第 {slot} 次    ·    第 {steps[0]} 至 {steps[-1]} 步",
         11.5, INK, False, "right")
    handles = [Patch(color=c, label=name) for name, c in PHASES]
    handles.append(Line2D([], [], color=INK, lw=3, label="邻居尚未进入本步"))
    fig.legend(handles=handles, frameon=False, fontsize=11, ncol=len(handles), loc="center",
               bbox_to_anchor=(.5, .49), labelcolor=INK, columnspacing=1.8)
    timeline(fig.add_axes([.10, .209, .86, .248]), steps, events)
    text(.035, .084, "数字为步号。深色横线标出接收方开始等待时，最晚的相邻进程还未开始同一步的区间。仅标出持续至少 1 µs 的区间。")
    text(.035, .043, "各进程使用同一单调时钟。接收等待包含邻居晚到及通信进展等因素。时间线只展示一次追踪的四个连续步骤。")
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        plot(args.source, args.output)
    except (OSError, ValueError, csv.Error, RuntimeError) as error:
        parser.error(str(error))
