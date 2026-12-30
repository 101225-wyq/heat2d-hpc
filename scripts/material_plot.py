"""Plot the analytical checks produced by material_study.py."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL


def plot(folder):
    def read(name):
        with (folder/(name+".csv")).open(newline="") as f:
            return list(csv.DictReader(f))

    profile = [r for r in read("profiles") if r["case"] == "layers"]
    convergence = read("convergence")
    plt.rcParams.update({"font.family": font(), "font.size": 11, "axes.labelcolor": MUTED,
                         "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.unicode_minus": False})
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 5.8))
    fig.subplots_adjust(left=.073, right=.965, bottom=.19, top=.71, wspace=.28)
    fig.text(.033, .91, "Heat2D   /   多材料导热与体热源", size=20, weight="bold")
    fig.text(.034, .836, "同一终止时刻 t = 1/64。左图核对界面温度分布，右图检验加密网格后全场误差的下降速度。",
             color=MUTED, size=12)
    for ax in (left, right):
        for side in ax.spines.values():
            side.set_visible(False)
        ax.grid(axis="y", color=GRID, lw=.8)
        ax.tick_params(length=0, pad=7)
        ax.set_axisbelow(True)

    left.set_title("双层平板沿 x 的温度剖面", loc="left", fontsize=13, weight="bold", pad=14)
    x = [float(r["x"]) for r in profile]
    left.axvspan(0, .5, color=RUST, alpha=.055)
    left.axvspan(.5, 1, color=TEAL, alpha=.06)
    left.axvline(.5, color=MUTED, ls="--", lw=1)
    left.plot(x, [float(r["exact"]) for r in profile], lw=2.4, color=BLUE, label="解析解")
    left.plot(x, [float(r["numerical"]) for r in profile], ls="", marker="o", ms=5,
              markevery=9, color=RUST, mfc="white", label="数值解（抽样）")
    left.text(.20, 35, "k = 1", color=RUST, weight="bold")
    left.text(.68, 58, "k = 4", color=TEAL, weight="bold")
    left.text(.52, 72, "材料界面", color=MUTED)
    left.set(xlim=(-.01, 1.01), ylim=(15, 105), ylabel="温度 T", xlabel="位置 x")
    left.legend(loc="upper right", frameon=False)

    right.set_title("最大绝对误差的网格收敛阶", loc="left", fontsize=13, weight="bold", pad=14)
    for case, label, color, marker in (("layers", "双层平板", BLUE, "o"),
                                       ("smooth", "二维连续变物性", TEAL, "s")):
        rows = [r for r in convergence if r["case"] == case]
        ns = [int(r["nx"]) for r in rows]
        errors = [float(r["max_error"]) for r in rows]
        p = float(rows[-1]["order_max"])
        right.loglog(ns, errors, color=color, marker=marker, lw=2, label=f"{label}   p = {p:.3f}")
    right.loglog([16, 64], [.09, .09/16], "--", lw=1.3, color=MUTED, label="二阶参考线")
    right.set(xlabel="x 方向区间数 N", ylabel="最大绝对误差", xlim=(6.7, 300), ylim=(8e-5, .2))
    right.xaxis.set_major_locator(FixedLocator([8, 16, 32, 64, 128, 256]))
    right.set_xticklabels([8, 16, 32, 64, 128, 256])
    right.xaxis.set_minor_locator(NullLocator())
    right.legend(loc="lower left", frameon=False, fontsize=10)
    fig.text(.034, .035, "双层算例沿 x 三倍加密，界面保持在相邻节点正中。二维算例沿两轴同时加密。p 取最后两档。",
             color=MUTED, size=10)
    fig.savefig(folder/"verification.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    plot(parser.parse_args().folder)
