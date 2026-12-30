"""Compare median implicit speedups at two error budgets and matched final error."""
import argparse
import csv
from math import ceil, floor, isclose, isfinite, log10
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL

PANELS = {"loose": "温度误差 ≤ 0.01", "tight": "温度误差 ≤ 0.003",
          "matched": "与显式的误差相差 ≤ 5%"}
METHODS = {"none": ("CG · 无预条件", RUST, "s", "--"),
           "jacobi": ("PCG · Jacobi", BLUE, "o", "-"),
           "line-x": ("PCG · x 向线预条件", TEAL, "^", "-.")}


def load(path):
    cases = {suite: {} for suite in PANELS}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            suite = row["suite"]
            if suite not in cases or (int(row["nx"]), int(row["ny"])) != (24, 16):
                continue
            ratio = int(row["ratio"])
            group = cases[suite].setdefault(ratio, {})
            method = row["method"]
            if ratio < 1 or method in group or (method != "explicit" and method not in METHODS):
                raise ValueError(f"invalid or duplicate point {suite} {ratio} {method}")
            err, total, tail, speed = (float(row[key]) for key in
                                       ("error", "total_ms", "p90_ms", "speedup"))
            if not all(isfinite(v) and v > 0 for v in (err, total, tail, speed)) or total > tail:
                raise ValueError(f"invalid timing or error {suite} {ratio} {method}")
            group[method] = (err, total, speed)

    for suite, groups in cases.items():
        for ratio, group in groups.items():
            if "explicit" not in group:
                raise ValueError(f"missing explicit reference {suite} {ratio}")
            ref, baseline, _ = group["explicit"]
            for method, (err, total, speed) in group.items():
                good = (abs(err/ref-1) <= .05+1e-10 if suite == "matched"
                        else err <= {"loose": .01, "tight": .003}[suite])
                if not good or not isclose(speed, baseline/total, rel_tol=1e-5):
                    raise ValueError(f"unverified speedup {suite} {ratio} {method}")
    return cases


def plot(folder):
    cases = load(folder/"summary.csv")
    vals = [v[2] for groups in cases.values() for group in groups.values() for v in group.values()]
    if not vals:
        raise ValueError("missing 24 by 16 comparison")
    ticks = [10.**i for i in range(floor(log10(min(vals))), ceil(log10(max(vals)))+1)]
    plt.rcParams.update({"font.family": font(), "font.size": 11, "axes.labelcolor": MUTED,
                         "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.unicode_minus": False})
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 6.1), sharey=True)
    fig.subplots_adjust(left=.084, right=.97, bottom=.225, top=.705, wspace=.16)
    fig.text(.032, .908, "Heat2D   /   隐式推进何时更快？", size=20, weight="bold")
    fig.text(.034, .834, "24 × 16 个区间，终止时刻 1/64。加速比按总耗时中位数计算，高于 1 倍时隐式更快。",
             color=MUTED, size=12)
    for ax, (suite, title) in zip(axes, PANELS.items()):
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.grid(axis="y", color=GRID, lw=.8)
        ax.tick_params(which="both", length=0, pad=7)
        ax.set_axisbelow(True)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_title(title, loc="left", fontsize=13, weight="bold", pad=14)
        ax.axhline(1, color=MUTED, lw=1.4, ls=(0, (4, 3)))
        groups = cases[suite]
        ratios = sorted(groups)
        for method, (label, color, mark, style) in METHODS.items():
            speed = [groups[r][method][2] if method in groups[r] else float("nan") for r in ratios]
            ax.plot(ratios, speed, color=color, marker=mark, ls=style, lw=1.95,
                    ms=6.2, markeredgewidth=.7, markeredgecolor="white", label=label)
        ax.set_xticks(ratios, labels=list(map(str, ratios)))
        if suite == "matched":
            ax.tick_params(axis="x", labelrotation=55)
        ax.set_xlabel("首段网格压缩倍数", labelpad=7)
        ax.margins(x=.065)
        if not any(len(g) > 1 for g in groups.values()):
            ax.text(.5, .68, "暂无对照数据", ha="center", transform=ax.transAxes, color=MUTED)

    axes[0].set_ylabel("加速比（显式 / 隐式）", labelpad=8)
    axes[0].set_yticks(ticks, labels=[f"{t:g}" for t in ticks])
    axes[0].set_ylim(min(vals)/1.7, ticks[-1]*1.3)
    fig.legend(*axes[0].get_legend_handles_labels(), ncol=3, loc="upper right",
               bbox_to_anchor=(.973, .975), frameon=False, fontsize=11, handlelength=2.4)
    fig.text(.034, .037, "误差取终时全场最大绝对温差。前两图采用共同误差上限，右图以显式误差为参照。两轴均用对数刻度，标记为实测点。",
             color=MUTED, size=10)
    fig.savefig(folder/"speedup.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    plot(parser.parse_args().folder)
