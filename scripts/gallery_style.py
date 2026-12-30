"""Common graphic conventions. All dimensions are relative to the same page."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "evidence"
INK = "#102942"
MUTED = "#475e70"
GRID = "#d7e1e8"
BLUE = "#2453af"
TEAL = "#00796f"
RUST = "#b4451b"
HEAT = plt.get_cmap("inferno")
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11, "text.color": INK,
    "axes.labelcolor": INK, "axes.edgecolor": GRID, "axes.labelpad": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "xtick.major.size": 0, "ytick.major.size": 0,
    "xtick.major.pad": 6, "ytick.major.pad": 6, "grid.color": GRID,
    "legend.frameon": False, "legend.fontsize": 10, "legend.borderaxespad": 0,
    "axes.axisbelow": True, "lines.linewidth": 2, "lines.markersize": 6,
    "savefig.facecolor": "white", "figure.facecolor": "white",
})


def require(condition, message):
    if not condition:
        raise ValueError(message)


def page(title, context, section, foot, dpi=150):
    fig = plt.figure(figsize=(12, 6.25), dpi=dpi)
    fig.text(.044, .913, title, fontsize=20, weight="bold")
    fig.text(.955, .921, "Heat2D    /    "+section, ha="right", color=TEAL,
             weight="bold", fontsize=11)
    fig.text(.045, .853, context, color=MUTED, fontsize=11.3)
    for y in (.816, .092):
        fig.add_artist(Line2D([.044, .956], [y, y], transform=fig.transFigure, lw=.85, color=GRID))
    fig.text(.044, .037, foot, color=MUTED, fontsize=10)
    return fig


def save(fig, out, name):
    path = out / (name+".png")
    fig.savefig(path, metadata={"Software": "Heat2D"})
    plt.close(fig)
    print(path, flush=True)


def panel(ax, title):
    ax.set_title(title, fontsize=12.3, weight="bold", pad=11, loc="left")


def line_axis(fig, left, width=.365, bottom=.235, height=.47):
    ax = fig.add_axes([left, bottom, width, height])
    ax.grid(axis="y", linewidth=.7)
    return ax
