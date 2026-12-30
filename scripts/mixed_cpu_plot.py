"""Separate guest switch evidence, probe overhead and uninstrumented timing."""
import argparse
import csv
from math import isclose, isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
from mixed_wave_plot import read
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

MODES = ("direct", "direct-wide")
PHASES = {"profile": "首轮", "replica": "复测"}
LEVELS = {"wall": "仅墙钟", "cpu": "加 CPU 时间与切换", "all": "再加周期与指令", "sparse": "每 8 步完整采样"}
KINDS = {"paused": "来宾线程切出", "cycles": "CPU 时间与周期同增",
         "gap": "CPU 时间增、周期不足", "uncertain": "其他"}
KEYS = [(p, m) for p in PHASES for m in MODES]


def spikes(path):
    result = {}
    for row in read(path, ("phase", "mode", "level", "threshold_us", "segments", "spikes", *KINDS)):
        if row["level"] != "all" or float(row["threshold_us"]) != 20:
            continue
        key = row["phase"], row["mode"]
        n, hits, *groups = (int(row[k]) for k in ("segments", "spikes", *KINDS))
        if (key in result or key not in KEYS or min(groups) < 0 or not (0 <= hits <= n) or n == 0
                or sum(groups) != hits):
            raise ValueError(f"inconsistent spike breakdown at {key}")
        result[key] = n, hits, groups
    if set(result) != set(KEYS):
        raise ValueError("incomplete spike breakdown")
    return result


def overhead(path):
    times = {}
    for row in read(path, ("phase", "mode", "level", "median_ms", "median_pct")):
        key = (row["phase"], row["mode"]), row["level"]
        dt, pct = float(row["median_ms"]), float(row["median_pct"])
        if key in times or not all(map(isfinite, (dt, pct))) or dt <= 0:
            raise ValueError(f"invalid sampling overhead at {key}")
        times[key] = dt, pct
    result = []
    for level in LEVELS:
        values = []
        for k in KEYS:
            dt, pct = times[k, level]
            if not isclose(pct, 100*(dt/times[k, "off"][0]-1), abs_tol=1e-5):
                raise ValueError(f"sampling time disagrees with change at {k}, {level}")
            values.append(pct)
        result.append(values)
    return result


def changes(source):
    result = []
    metrics = (("median", "中位数", BLUE), ("p90", "P90", TEAL))
    fields = [f"{m}_{suffix}" for m, *_ in metrics for suffix in ("ms", "pct", "low", "high")]
    for phase, label in (("first", "首轮"), ("repeat", "复测")):
        orig, wide = read(source/phase/"summary.csv", ("mode", *fields))
        if (orig["mode"], wide["mode"]) != MODES:
            raise ValueError("expected direct and direct-wide")
        for metric, name, colour in metrics:
            a = float(orig[f"{metric}_ms"])
            b, value, lo, hi = [float(wide[f"{metric}_{f}"]) for f in ("ms", "pct", "low", "high")]
            if (not all(map(isfinite, (a, b, value, lo, hi))) or min(a, b) <= 0 or lo > hi
                    or not isclose(value, 100*(b/a-1), abs_tol=1e-5)):
                raise ValueError(f"invalid timing for {label}, {name}")
            result.append((label, name, colour, a, b, value, lo, hi))
    return result


def plot(source, output):
    if output.suffix.lower() != ".png":
        raise ValueError("expected PNG output")
    samples = spikes(source/"spikes.csv")
    costs = overhead(source/"overhead.csv")
    times = changes(source)
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    fig = plt.figure(figsize=(16, 10), facecolor="white")

    def text(x, y, words, size=11, color=MUTED, bold=False, align="left"):
        fig.text(x, y, words, fontsize=size, color=color, va="center", ha=align,
                 weight="bold" if bold else "normal")

    def rect(x, y, w, h, color, alpha=1):
        fig.add_artist(Rectangle((x, y), w, h, facecolor=color, alpha=alpha, edgecolor="none",
                                 transform=fig.transFigure, zorder=0))

    text(.035, .95, "Heat2D    /    独立行计算的耗时突增与向量化对照", 20, INK, True)
    text(.965, .95, "DRNR    ·    每轴 256 个区间    ·    96 步    ·    4 个进程 × 2 个线程",
         11.5, INK, True, "right")
    text(.035, .899, "两种内核保持 direct 通信、线程分工和 CPU 绑定。诊断只观察相邻通信操作之间的计算段，性能另用无采样程序测量。", 11.5)
    for y in (.866, .487, .106):
        rect(.035, y, .93, .0012, GRID)

    text(.035, .826, "完整采样    /    独立计算段墙钟时间突增 ≥ 20 µs", 13.5, INK, True)
    text(.965, .826, "右侧四列为突增段数及其在本行突增段中的占比", 10.5, MUTED, False, "right")
    for x, name in ((.035, "批次"), (.105, "内核"), (.224, "突增段 / 总段数")):
        text(x, .775, name, 11, INK, True)
    coords = (.375, .527, .679, .831)
    for x, name in zip(coords, KINDS.values()):
        text(x, .775, name, 11, INK, True)
    for i, key in enumerate(KEYS):
        phase, mode = key
        color = (BLUE, TEAL)[i%2]
        y = .721-i*.063
        n, hits, parts = samples[key]
        text(.035, y, PHASES[phase])
        text(.105, y, mode, 11, color, True)
        text(.224, y, f"{hits:,}  /  {n:,}", 11, INK)
        for x, count in zip(coords, parts):
            fraction = count/hits if hits else 0
            share = f"{fraction:.1%}" if hits else "—"
            text(x, y+.005, f"{count:,}   ({share})", 10.5, INK)
            rect(x, y-.019, .13, .006, "#e9eef4")
            rect(x, y-.019, .13*fraction, .006, color)

    text(.035, .447, "采样开销    /    相对同版关闭采样的中位耗时变化", 13, INK, True)
    text(.529, .447, "无采样对照    /    direct-wide 相对 direct", 13, INK, True)
    rect(.505, .14, .001, .322, GRID)
    width = .078
    for j, (phase, mode) in enumerate(KEYS):
        x = .205+j*width
        text(x, .391, PHASES[phase], 10.5, MUTED, False, "center")
        text(x, .361, mode, 10, (BLUE, TEAL)[j%2], True, "center")
    scale = max(1, *(abs(v) for group in costs for v in group))
    for i, (name, group) in enumerate(zip(LEVELS.values(), costs)):
        y = .309-i*.047
        text(.035, y, name, 10.5, INK)
        for j, v in enumerate(group):
            x = .205+j*width
            rect(x-.0375, y-.021, .075, .042, RUST if v>0 else TEAL, .05+.25*abs(v)/scale)
            text(x, y, f"{v:+.1f}%", 10.5, INK, False, "center")

    text(.529, .374, "批次与指标", 10.5, INK, True)
    text(.652, .374, "原版 → 优化版 / ms", 10.5, INK, True, "center")
    text(.826, .374, "按作业重采样的 95% 区间", 10.5, INK, True, "center")
    text(.965, .374, "变化", 10.5, INK, True, "right")
    ax = fig.add_axes([.73, .1455, .18, .188])
    ax.spines[:].set_visible(False)
    ax.grid(axis="x", color=GRID, lw=.8)
    ax.tick_params(length=0, pad=5, colors=MUTED, labelsize=9)
    ax.set(yticks=[], ylim=(3.5, -.5))
    ax.set_axisbelow(True)
    ax.axvline(0, color=MUTED, lw=1)
    for i, (phase, name, color, a, b, value, lo, hi) in enumerate(times):
        y = .31-i*.047
        text(.529, y, phase+"  "+name, 10, color, True)
        text(.652, y, f"{a:.3f} → {b:.3f}", 10.5, INK, False, "center")
        ax.hlines(i, lo, hi, lw=2.2, color=color)
        ax.vlines([lo, hi], i-.1, i+.1, lw=1.4, color=color)
        ax.scatter(value, i, color=color, s=56, edgecolors="white", lw=1, zorder=3)
        text(.965, y, f"{value:+.2f}%", 10.5, color, True, "right")
    ax.locator_params(axis="x", nbins=4)
    ax.xaxis.set_major_formatter("{x:g}%")
    text(.035, .073, "来宾线程切出表示 WSL 中的切出区间覆盖至少一半额外耗时。线程 CPU 时间与用户态周期的变化不能单独判定宿主机是否暂停执行。", 10.8)
    text(.035, .037, "左下图仅统计采样期间的推进耗时。右下图按独立作业重采样，负值表示用时缩短，区间横跨零表示变化方向仍不确定。", 10.8)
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
    except (OSError, ValueError, csv.Error, KeyError, RuntimeError) as error:
        parser.error(str(error))
