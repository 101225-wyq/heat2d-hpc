"""Plot uninstrumented solve distributions apart from the barrier clocks."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from selection_plot import INK, GRID

OLD, NEW = "#385788", "#008477"
ACCENT = "#cf581f"


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def plot(root, out):
    plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": GRID})
    fig, (a,b) = plt.subplots(1,2,figsize=(13.2,6.4),gridspec_kw={"width_ratios":[1.34,1]})
    fig.subplots_adjust(left=.088, right=.965, bottom=.235, top=.675, wspace=.36)
    fig.text(.04,.916,"Heat2D   /   Tail latency and thread synchronization",
             fontsize=21,weight="bold")
    fig.text(.04,.849,"2048 × 2048 interior points     /     96 steps     /     4 MPI ranks × 2 threads"
             "     /     V3.2 vs. V3.3",fontsize=12)
    for ax,title in [(a,"Independent builds   ·   32 solves per row"),
                     (b,"Worker wait at block barriers")]:
        ax.set_title(title,loc="left",fontsize=13,pad=18,weight="bold",color=INK)
        ax.spines[["top","left","right"]].set_visible(False)
        ax.tick_params(axis="y",length=0,pad=9)
        ax.grid(True,axis="x",color=GRID,lw=.8)
        ax.set_axisbelow(True)
    for i,layout in enumerate(("spread","front","back")):
        d = root/("snapshot" if not i else "snapshot-"+layout)
        summary, raw = read(d/"summary.csv"), read(d/"raw/timings.csv")
        for j,(mode,color) in enumerate((("A",OLD),("B",NEW))):
            y = 2-i + (.19 if not j else -.19)
            row, = [r for r in summary if r["batch"]=="all" and r["mode"]==mode]
            x = [float(r["seconds"])*1000 for r in raw if r["batch"][1]==mode]
            # Vertical offsets only distinguish superimposed observations.
            a.scatter(x,[y+.026*((k*3)%7-3) for k in range(len(x))],s=17,alpha=.5,
                      color=color,edgecolor="none")
            p90 = float(row["p90_ms"])
            a.plot(p90,y,marker="|",ms=16,mew=2.4,color=color)
            a.text(p90+1.8,y+.105,f"{p90:.1f}",color=color,fontsize=9,weight="bold")
    a.set(yticks=[0,1,2],yticklabels=["Back","Front","Spread"],ylim=(-.52,2.52),
          xlabel="Wall time (ms)")
    a.legend(handles=[Line2D([],[],marker="o",ls="",color=c,label=t) for c,t in
                      ((OLD,"V3.2"),(NEW,"V3.3"))]+[Line2D([],[],marker="|",ms=13,mew=2,
                         ls="",color=INK,label="P90")],loc="upper left",ncol=3,
             frameon=False,bbox_to_anchor=(-.055,-.185),columnspacing=1.3)
    rows = [r for r in read(root/"front-profile.csv") if r["nx"]=="2048"]
    for i,row in enumerate(rows):
        for key,dy,color in [("worker_bulk_ms",.16,ACCENT),("worker_edge_ms",-.16,NEW)]:
            value=float(row[key])
            b.barh(3-i+dy,value,.26,color=color)
            b.text(value+.38,3-i+dy,f"{value:.2f}",va="center",fontsize=9,color=color)
    b.set(yticks=[3,2,1,0],yticklabels=["V3.2","Tile 8","V3.3","Front 8"],xlim=(0,30),
          xlabel="Median cumulative wait (ms)")
    b.legend(handles=[Patch(color=ACCENT,label="After interior"),Patch(color=NEW,label="After edges")],
             loc="upper left",ncol=2,frameon=False,bbox_to_anchor=(-.04,-.185),columnspacing=1.1)
    fig.text(.04,.033,"Left  ·  Trace-free runs in alternating order.     Right  ·  8 separate diagnostics,"
             " rank means then medians, probe and odd tail excluded.", fontsize=10)
    fig.savefig(out,dpi=150,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
