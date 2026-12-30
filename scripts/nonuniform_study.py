"""Wall step on three grids. Compare equal work and a common stability margin."""
import argparse
import csv
from math import ceil
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL

NX, NY, END = 32, 16, 1/1024
WALLS = ("D:100", "D:0", "N:0", "N:0")
GRIDS = ((.75, "左壁加密", TEAL, "o"), (0., "均匀网格", BLUE, "s"), (-.75, "右壁加密", RUST, "^"))
COMMON = np.linspace(0., 1., 4097)


def exact(x):
    # Unit diffusivity, initial temperature zero, left wall jumps to 100.
    # At END even the first omitted sine term is bounded by 3e-40.
    a = np.pi*np.arange(1, 97)[:, None]
    return 100*(1-x) - 200*np.sum(np.sin(a*x)*np.exp(-END*a*a)/a, axis=0)


def solve(exe, grid, steps, dt, x):
    cmd = [exe, "uniform", *grid, str(steps), str(dt), "0", *WALLS]
    result = subprocess.check_output(cmd, text=True)
    rows = csv.reader(result.splitlines())
    if next(rows) != ["i", "j", "x", "y", "u"]:
        raise ValueError("unexpected field header")
    u = np.full((NY+1, NX+1), np.nan)
    for i, j, xx, yy, value in rows:
        i, j, v = int(i), int(j), float(value)
        if not (0 <= i <= NX and 0 <= j <= NY and np.isnan(u[j, i])
                and float(xx) == x[i] and float(yy) == j/NY and 0 <= v <= 100):
            raise ValueError(f"invalid node ({i}, {j})")
        u[j, i] = v
    if not np.isfinite(u).all():
        raise ValueError("incomplete field")

    # Uniform in y. Check every row against a 1-D balance of face fluxes.
    h = np.diff(x)
    ref = np.zeros_like(x)
    ref[0] = 100.
    for _ in range(steps):
        ref[1:-1] += 2*dt*np.diff(np.diff(ref)/h)/(h[:-1]+h[1:])
    np.testing.assert_allclose(u, np.broadcast_to(ref, u.shape), atol=1e-12, rtol=0)
    return u


def study(exe):
    fine = exact(COMMON)
    summary, profiles = [], []
    for bias, *_ in GRIDS:
        grid = list(map(str, (NX, NY, bias, 0)))
        s = np.linspace(0., 1., NX+1)
        x = s + bias*s*(s-1)
        h = np.diff(x)
        analytic = exact(x)
        wx = np.diff(np.r_[0., (x[1:]+x[:-1])/2, 1.])
        wy = np.full(NY+1, 1/NY)
        wy[[0, -1]] *= .5
        limit = float(subprocess.check_output([exe, "limit", *grid, *WALLS], text=True))
        # Both x endpoints are fixed. Every free y row has rate sum 2*NY².
        expected = 1/(np.max(2/(h[1:]*h[:-1])) + 2*NY**2)
        np.testing.assert_allclose(limit, expected, atol=0, rtol=1e-14)
        for policy, steps in (("fixed", 64), ("limit80", ceil(END/(.8*limit)))):
            dt = END/steps
            if dt > limit:
                raise ValueError("unsafe step")
            u = solve(exe, grid, steps, dt, x)
            mid = u[NY//2]
            err = u-analytic
            dense = np.abs(np.interp(COMMON, x, mid)-fine)
            summary.append(dict(policy=policy, nx=NX, ny=NY, bias_x=bias, time=END,
                                hx_min=h.min(), hx_left=h[0], dt_limit=limit, steps=steps, dt=dt,
                                node_max=np.abs(err).max(), l2=np.sqrt(np.sum(wy[:, None]*wx*err**2)),
                                y_spread=np.ptp(u, axis=0).max(), common_max=dense.max(),
                                common_peak_x=COMMON[dense.argmax()]))
            for i, value in enumerate(analytic):
                profiles.append(dict(policy=policy, bias_x=bias, i=i, j=NY//2, x=x[i],
                                     u=mid[i], exact=value, error=mid[i]-value))
    return summary, profiles


def plot(summary, profiles, path):
    plt.rcParams.update({"font.family": font(), "axes.unicode_minus": False,
                         "text.color": INK, "axes.labelcolor": MUTED, "font.size": 11})
    fig = plt.figure(figsize=(14, 7))
    fig.text(.055, .918, "左壁突然升温，网格加密在哪里最有效？", size=21, weight="bold")
    fig.text(.055, .86, "初温 0，左壁 100，右壁 0，上下绝热    ·    32 × 16 个区间    ·    α = 1    ·    t = 1/1024", color=MUTED, size=12)
    ax = fig.add_axes([.065, .225, .405, .49])
    bars = fig.add_axes([.615, .225, .35, .49])
    for panel, axis in ((ax, "y"), (bars, "x")):
        panel.spines[:].set_visible(False)
        panel.tick_params(length=0, pad=6, colors=MUTED)
        panel.set_axisbelow(True)
        panel.grid(axis=axis, color=GRID, lw=.9)

    ax.set_title("左壁附近的温度剖面  ·  均推进 64 步", loc="left", pad=16, weight="bold")
    ax.set(xlim=(0, .16), ylim=(-2, 102), xlabel="距左壁的距离 x", ylabel="温度")
    ax.plot(COMMON, exact(COMMON), color=INK, ls="--", lw=1.8, zorder=4, label="解析解")
    bars.set_title("全域插值最大误差  ·  4,097 个共同位置", loc="left", pad=16, weight="bold")
    bars.set(xlim=(0, 11), ylim=(-.52, 2.52), xticks=range(0, 11, 2),
             yticks=[2, 1, 0], yticklabels=[g[1] for g in GRIDS], xlabel="最大绝对误差")
    for pos, (bias, label, color, marker) in enumerate(GRIDS):
        rows = [r for r in profiles if r["bias_x"] == bias and r["policy"] == "fixed"]
        ax.plot([r["x"] for r in rows], [r["u"] for r in rows], marker=marker, ms=5.5,
                color=color, lw=1.6, label=label)
        for r in summary:
            if r["bias_x"] != bias:
                continue
            fixed = r["policy"] == "fixed"
            y = 2-pos+(.17 if fixed else -.17)
            val = r["common_max"]
            bars.barh(y, val, .26, color=color, alpha=1 if fixed else .35)
            bars.text(val+.12, y, f'{val:.2f}  ·  {r["steps"]} 步', va="center", fontsize=10)
    ax.legend(loc="upper right", edgecolor="none", framealpha=1.)
    fig.text(.055, .065, "深色条采用相同步长。浅色条按各自稳定上限的 80% 计算步数，向上取整后调整步长以对齐终点。", color=MUTED)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    summary, profiles = study(args.exe.resolve())
    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in (("refinement", summary), ("profiles", profiles)):
        with (args.out/(name+".csv")).open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    plot(summary, profiles, args.out/"refinement.png")


if __name__ == "__main__":
    main()
