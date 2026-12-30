"""First three-hop stalls, ordinary timing effects and the two preceding barriers."""
import argparse
from collections import Counter
import csv
from math import isclose, isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, TEAL
from mixed_wave_plot import MARKS, PEER, read
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

PHASES = {"first": "首轮", "repeat": "复测", "plain": "全程无追踪"}
KINDS = {"worker": "工作线程用时长", "primary": "主线程用时长", "exit": "退出时差",
         "initial": "前序不足", "other": "其他"}
KEY = "job slot mode step rank kind".split()
METRICS = (("median", "中位数", BLUE, "o"), ("p90", "P90", TEAL, "D"))
COLOURS = ((BLUE, "步内工作（含其他通信）"), ("#ed9538", "等接收"),
           ("#b6cbea", "等另一线程到达"), (TEAL, "到齐至各自退出"))


def starts(path):
    samples = {}
    for r in read(path, KEY):
        if r["mode"] != "direct":
            continue
        key = r["job"], r["slot"]
        if (key in samples or r["kind"] not in KINDS or int(r["rank"]) not in (0, 3)
                or not 1 <= int(r["step"]) <= 94):
            raise ValueError(f"invalid first three-hop event in {path}")
        samples[key] = r
    return samples


def effects(path):
    fields = [f"{metric}_{tag}" for metric, *_ in METRICS for tag in ("ms", "pct", "low", "high")]
    a, b = read(path, ("mode", *fields))
    if a["mode"] != "direct" or b["mode"] != "direct-pair":
        raise ValueError(f"unexpected modes in {path}")
    for metric, *_ in METRICS:
        t0 = float(a[f"{metric}_ms"])
        t1, change, low, high = (float(b[f"{metric}_{tag}"]) for tag in ("ms", "pct", "low", "high"))
        if (not all(map(isfinite, (t0, t1, change, low, high))) or min(t0, t1) <= 0 or low > high
                or not isclose(change, 100*(t1/t0-1), abs_tol=1e-6)):
            raise ValueError(f"invalid timing in {path}")
        yield change, low, high


def example(source, samples):
    info, = read(source/"example_info.csv", ("phase", *KEY))
    phase, key = info["phase"], (info["job"], info["slot"])
    r = samples.get(phase, {}).get(key)
    if not r or any(r[k] != info[k] for k in KEY):
        raise ValueError("example does not match a first direct stall")
    s, rank = int(r["step"]), int(r["rank"])
    events = {}
    for row in read(source/"example.csv", (*KEY[:-1], *MARKS, *PEER)):
        k = int(row["step"]), int(row["rank"])
        p = tuple(int(row[f]) for f in MARKS)
        w = tuple(int(row[f]) for f in PEER)
        if (k in events or any(row[f] != r[f] for f in KEY[:3]) or p != tuple(sorted(p))
                or w != tuple(sorted(w)) or max(p[-2], w[-2]) > min(p[-1], w[-1])):
            raise ValueError("invalid example timeline")
        events[k] = p, w
    if s < 3 or events.keys() != {(j, i) for j in range(s-2, s+3) for i in range(4)}:
        raise ValueError("expected five consecutive steps on all four ranks")
    for j in range(1, 4):
        dest = j if rank == 0 else 3-j
        recv = events[s+j-1, dest][0]
        if not recv[2] < events[s, rank][0][0] <= recv[3]:
            raise ValueError("example does not contain the expected three hops")
    return info, [events[i, rank] for i in (s-2, s-1)]


def frame(ax):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=8, colors=INK, labelsize=10.5)
    ax.grid(axis="x", color=GRID, lw=.8)
    ax.set_axisbelow(True)


def legend(fig, x, y, handles):
    fig.legend(handles=handles, frameon=False, fontsize=10.5, ncol=len(handles),
               loc="center", bbox_to_anchor=(x, y), labelcolor=INK, columnspacing=1.8)


def counts(fig, samples):
    ax = fig.add_axes([.15, .539, .305, .218])
    frame(ax)
    rows = []
    handles = []
    for i, (phase, trials) in enumerate(samples.items()):
        values = Counter(r["kind"] for r in trials.values())
        n = len(trials)
        colour = [BLUE, TEAL][i]
        handles.append(Patch(color=colour, label=f"{PHASES[phase]}   n = {n}"))
        for j, kind in enumerate(KINDS):
            rows.append((j-.18+.36*i, colour, values[kind], n))
    extent = max(1, *(v for _, _, v, _ in rows))
    for y, colour, value, n in rows:
        ax.barh(y, value, color=colour, height=.27)
        label = f"{value}   ({100*value/n:.0f}%)" if n else "—"
        ax.text(value+.025*extent, y, label, va="center", color=colour, size=10)
    ax.set(yticks=range(len(KINDS)), yticklabels=KINDS.values(), xticks=[],
           xlim=(0, 1.33*extent), ylim=(len(KINDS)-.5, -.5))
    legend(fig, .245, .783, handles)


def forest(fig, changes):
    ax = fig.add_axes([.608, .543, .273, .207])
    frame(ax)
    ax.axvline(0, lw=1.2, color=MUTED)
    handles = []
    for i, (_, name, colour, marker) in enumerate(METRICS):
        handles.append(Line2D([], [], color=colour, marker=marker, label=name))
        for j, values in enumerate(changes):
            point, low, high = values[i]
            y = j-.17+.34*i
            ax.hlines(y, low, high, lw=2.1, color=colour)
            ax.vlines([low, high], y-.055, y+.055, lw=1.5, color=colour)
            ax.scatter([point], [y], color=colour, marker=marker, s=50,
                       edgecolors="white", lw=.8, zorder=3)
            ax.text(1.28, y, f"{point:+.2f}%", transform=ax.get_yaxis_transform(),
                    va="center", ha="right", color=colour, weight="bold", size=11)
    ax.set(ylim=(2.5, -.5), yticks=range(3), yticklabels=PHASES.values())
    ax.xaxis.set_major_formatter("{x:g}%")
    ax.locator_params(axis="x", nbins=5)
    legend(fig, .735, .783, handles)


def barriers(fig, s, events):
    ax = fig.add_axes([.145, .171, .51, .188])
    frame(ax)
    t0 = min(t[0] for t in events[0])
    length = (max(t[-1] for t in events[1])-t0)/1000
    heights = [0, 1, 2.5, 3.5]
    labels = [f"第 {j} 步    {name}" for j in (s-2, s-1) for name in ("主线程", "工作线程")]
    ax.set(yticks=heights, yticklabels=labels, ylim=(4.1, -.6), xlim=(-.01*length, 1.01*length))
    ax.set_xlabel("距所示两步中最早开始时刻的时间  /  µs", color=MUTED, labelpad=6, fontsize=10.5)
    columns = (1.16, 1.36, 1.56)
    for x, label in zip(columns, ("开始差", "到达差", "退出差")):
        ax.text(x, -.5, label, transform=ax.get_yaxis_transform(), color=INK, size=11,
                va="center", ha="center", weight="bold")
    ax.axhline(1.75, color=GRID, lw=.9, xmax=1.6, clip_on=False)
    for i, (p, w) in enumerate(events):
        joined = max(p[-2], w[-2])
        for role, row in enumerate((p, w)):
            y = 2.5*i+role
            segments = [(row[0], row[-2], 0), (row[-2], joined, 2), (joined, row[-1], 3)]
            if role == 0:
                segments.append((p[2], p[3], 1))
            for a, b, colour in segments:
                ax.barh(y, (b-a)/1000, left=(a-t0)/1000, height=.56, color=COLOURS[colour][0])
            ax.vlines([(row[0]-t0)/1000, (row[-1]-t0)/1000], y-.32, y+.32, lw=.85, color=INK)
        for x, k in zip(columns, (0, -2, -1)):
            gap = (w[k]-p[k])/1000
            ax.text(x, i*2.5+.53, f"{gap:+.2f}", transform=ax.get_yaxis_transform(), size=11.5,
                    color=INK, weight="bold" if abs(gap) >= 10 else "normal", va="center", ha="center")
    legend(fig, .347, .389, [Patch(color=c, label=t) for c, t in COLOURS])


def plot(source, output):
    if output.suffix.lower() != ".png":
        raise ValueError("expected a PNG file")
    samples = {name: starts(source/name/"starts.csv") for name in ("first", "repeat")}
    info, events = example(source, samples)
    changes = [list(effects(source/phase/"summary.csv")) for phase in PHASES]
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(16, 10), facecolor="white")

    def text(x, y, words, size=11.5, colour=MUTED, bold=False, ha="left"):
        fig.text(x, y, words, size=size, color=colour, va="center", ha=ha,
                 weight="bold" if bold else "normal")

    text(.035, .952, "Heat2D    /    线程同步与相邻进程的等待传播", 20, INK, True)
    text(.965, .952, "DRNR    ·    256 × 256 个区间    ·    96 步    ·    4 个进程 × 2 个线程",
         12, INK, True, "right")
    text(.035, .9, "固定 direct 通信方式、分区和 CPU 绑定。左图用追踪记录定位首次三跳等待，右图以常规推进时间比较双线程同步方案 direct-pair 和原版 direct。")
    for y in (.87, .48, .108):
        fig.add_artist(Line2D([.035, .965], [y, y], color=GRID, lw=1, transform=fig.transFigure))
    text(.035, .835, "原版首次三跳前的特征   /   求解次数与占比", 13.5, INK, True)
    text(.509, .835, "耗时相对变化   /   按作业重采样的 95% 区间", 13.5, INK, True)
    counts(fig, samples)
    forest(fig, changes)
    s = int(info["step"])
    text(.035, .44, f"第 {s} 步传播前的两次同步   /   rank {info['rank']}", 13.5, INK, True)
    text(.965, .44, f"{PHASES[info['phase']]} direct    ·    作业 {info['job']} 第 {info['slot']} 次求解"
         f"    ·    {KINDS[info['kind']]}", 11.5, INK, False, "right")
    text(.835, .389, "工作线程减主线程   /   µs", 11.5, INK, True, "center")
    barriers(fig, s, events)
    text(.035, .074, "左上图仅统计出现三跳等待的求解，每次计一次。主线程用时含通信。右上图负值表示用时缩短，全程无追踪的作业不附带诊断求解。", 10.8)
    text(.035, .036, "下图各时刻差为正表示工作线程更晚。到齐至退出包含运行库和线程调度等开销，时间差本身无法确定延迟原因。", 10.8)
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
