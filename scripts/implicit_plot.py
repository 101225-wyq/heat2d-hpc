"""Plot modal decay and time convergence for the backward Euler study."""
import argparse
import csv
from math import isclose, isfinite, log
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL


def plot(folder):
    with (folder/"convergence.csv").open(newline="") as f:
        rows = sorted(csv.DictReader(f), key=lambda r: float(r["dt"]))
    ratio, dt, values, errors = ([float(r[key]) for r in rows]
                                 for key in ("ratio", "dt", "numerical", "time_error"))
    if len(rows) < 2 or not all(x > 0 and isfinite(x) for x in ratio + dt + errors):
        raise ValueError("expected positive step ratios, time steps and errors")
    exact = float(rows[0]["exact"])
    final = dt[0]*int(rows[0]["steps"])
    if any(not isclose(float(r["exact"]), exact) or
           not isclose(float(r["dt"])*int(r["steps"]), final) for r in rows):
        raise ValueError("inconsistent exact solution or final time")
    order = float(rows[0]["order"] or log(errors[1]/errors[0])/log(dt[1]/dt[0]))

    plt.rcParams.update({"font.family": font(), "font.size": 11, "axes.labelcolor": MUTED,
                         "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.unicode_minus": False})
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 5.8))
    fig.subplots_adjust(left=.086, right=.967, bottom=.19, top=.71, wspace=.29)
    fig.text(.033, .91, "Heat2D   /   后向 Euler 的时间精度", size=20, weight="bold")
    fig.text(.034, .836, f"固定空间网格，在 t = {final:.6g} 比较同一热模态。步长越大，数值解保留的振幅越高。",
             color=MUTED, size=12)
    for ax in (left, right):
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.grid(axis="y", color=GRID, lw=.8)
        ax.tick_params(which="both", length=0, pad=7)
        ax.set_axisbelow(True)

    left.set_title("离散热模态的终值", loc="left", fontsize=13, weight="bold", pad=14)
    left.semilogx(ratio, values, color=BLUE, marker="o", lw=2.2, label="后向 Euler")
    left.axhline(exact, color=RUST, ls="--", lw=1.6, zorder=1.8,
                 label=f"半离散精确解   {exact:.6g}")
    ticks = ratio[::(len(rows)+9)//10]
    if ticks[-1] != ratio[-1]:
        ticks.append(ratio[-1])
    if ratio[0] <= 1 < ratio[-1]:
        left.axvline(1, ymax=.68, color=MUTED, ls=":", lw=1.3, zorder=1.7)
        left.text(1, .7, "显式上限", transform=left.get_xaxis_transform(),
                  color=MUTED, fontsize=10, ha="left" if ratio[0] == 1 else "center")
        if not any(isclose(x, 1) for x in ticks):
            ticks.append(1)
            ticks.sort()
    left.set_xticks(ticks, labels=[f"{x:.4g}" for x in ticks])
    left.xaxis.set_minor_locator(NullLocator())
    left.ticklabel_format(axis="y", useOffset=False)
    left.margins(y=.12)
    left.set(xlabel="时间步长 / 显式步长上限", ylabel="终值振幅")
    left.legend(loc="upper left", frameon=False, fontsize=10)

    right.set_title("时间离散误差随步长的变化", loc="left", fontsize=13, weight="bold", pad=14)
    right.loglog(dt, errors, color=TEAL, marker="o", lw=2.2, label=f"时间误差   p = {order:.3f}")
    right.loglog(dt, [2*errors[0]*t/dt[0] for t in dt], "--", color=MUTED, lw=1.4, label="一阶参考线")
    right.set(xlabel="时间步长 Δt", ylabel="绝对误差")
    right.legend(loc="upper left", frameon=False, fontsize=10)
    fig.text(.034, .035, "半离散精确解保留原网格，按连续时间求解。两条横轴均为对数刻度。收敛阶 p 取最小的两档步长。",
             color=MUTED, size=10)
    fig.savefig(folder/"verification.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    plot(parser.parse_args().folder)
