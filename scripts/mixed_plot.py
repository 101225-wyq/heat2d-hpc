"""Plot two CLI fields and the independent smooth eigenmode refinement."""
import csv
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from batch_plot import font


def solve(binary, n, steps):
    cmd = [binary, "uniform", str(n), str(steps), str(1/(8*n*n)), "20",
           "D:40", "R:2:0", "N:4", "R:2:10"]
    table = np.loadtxt(subprocess.check_output(cmd, text=True).splitlines()[1:], delimiter=",")
    return table[:, 2].reshape(n+1, n+1)


def plot(binary, output):
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False})
    ink, muted = "#16314a", "#466378"
    fig = plt.figure(figsize=(15, 6.45), facecolor="white")

    def label(x, y, s, size=11, color=ink, **kwargs):
        fig.text(x, y, s, fontsize=size, color=color, va="center", **kwargs)

    label(.045, .926, "混合边界    /    角点温度由哪些条件决定？", 21, weight="bold")
    label(.045, .842, "左壁恒温 40    ·    下壁外法向梯度 +4    ·    右壁和上壁对流换热，换热系数均为 2，流体温度分别为 0 和 10", 12, muted)
    label(.045, .747, "01    角点的第一步", 14, weight="bold")
    label(.346, .747, "02    温度场的演化", 14, weight="bold")
    label(.684, .747, "03    解析算例的网格收敛", 14, weight="bold")
    for x, n, steps in [(.055, 2, 1), (.347, 32, 1024)]:
        ax = fig.add_axes([x, .216, .222, .475])
        field = solve(binary, n, steps)
        coord = np.linspace(0, 1, n+1)
        if n == 2:
            np.testing.assert_allclose(field, [[40, 23, 15.5], [40, 22.5, 15], [40, 20, 12.5]])
            im = ax.imshow(field, origin="lower", vmin=10, vmax=40, cmap="coolwarm")
            types = {(0, 0): "D + N", (0, 2): "D + R", (2, 0): "N + R", (2, 2): "R + R"}
            for j, i in np.ndindex(field.shape):
                text = f"{field[j, i]:g}"
                if (i, j) in types:
                    text += "\n" + types[i, j]
                ax.text(i, j, text, ha="center", va="center", weight="bold", fontsize=12,
                        color="white" if field[j, i] >= 35 or field[j, i] < 14 else ink)
            ax.set(xticks=range(3), yticks=range(3), xlabel="i", ylabel="j")
        else:
            im = ax.pcolormesh(coord, coord, field, shading="nearest", vmin=10, vmax=40, cmap="coolwarm")
            ax.set(aspect="equal", xlim=(0, 1), ylim=(0, 1), xticks=[0, .5, 1], yticks=[0, .5, 1],
                   xlabel="x", ylabel="y")
        label(x+.111, .10, f"N = {n}     /     t = {steps/(8*n*n):g}", 11, ha="center")
    fig.colorbar(im, cax=fig.add_axes([.582, .217, .011, .474]), label="无量纲温度")
    with (output/"convergence.csv").open() as file:
        rows = list(csv.DictReader(file))
    mesh = np.array([int(r["N"]) for r in rows])
    ax = fig.add_axes([.719, .218, .248, .469])
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    for key, name, color, marker in (("max_error", "最大误差", "#1d5596", "o"),
                                     ("l2_error", "加权 L2", "#008078", "s")):
        ax.plot(mesh, [float(r[key]) for r in rows], marker=marker, label=name, color=color)
    ax.plot(mesh, .0625*(mesh[0]/mesh)**2, "--", color="#ba761f", label="二阶参考")
    ax.set_xticks(mesh, [str(n) for n in mesh])
    ax.set_xlabel("每轴区间数 N")
    ax.grid(alpha=.22)
    ax.legend(frameon=False)
    label(.843, .10, f"最大误差末阶 {float(rows[-1]['order_max']):.5f}", ha="center")
    label(.045, .035, "前两图共用色标，初始自由节点温度为 20。D 表示恒温，N 表示指定梯度，R 表示对流。", 10, muted)
    label(.684, .035, "右图使用独立的光滑解析解，终止时刻固定为 1/16。", 10, muted)
    fig.savefig(output/"mixed.png", dpi=130)
    plt.close(fig)
