"""Show conditional recovery alongside all six-solve group timings."""
import argparse
import csv
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL


POLICY = {"F": "No monitoring", "M": "Monitor only", "S": "Rebind in place",
          "B": "Rotate MPI ranks", "E": "Swap thread roles",
          "b": "Rotate after two", "e": "Swap after two"}
COLORS = {"F": BLUE, "M": BLUE, "S": MUTED, "B": TEAL, "E": TEAL, "b": RUST, "e": RUST}
LIGHT = "#acd5e8"


def load(directory):
    groups = {"screen": {}, "confirm": {}, "repeat": {}}
    recovery = {}
    with (directory/"summary.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            stage,mode = row["stage"],row["mode"]
            if stage not in groups:
                continue
            n = int(row["n"])
            q = tuple(float(row[k]) for k in ("p10_ms","median_ms","p90_ms"))
            if (mode not in POLICY or mode in groups[stage] or n<=0
                    or not 0<q[0]<=q[1]<=q[2] or not isfinite(q[2])):
                raise ValueError(f"invalid timing summary {stage} {mode}")
            groups[stage][mode] = q,n
            if stage=="screen":
                hits = int(row["triggered"])
                if not 0<=hits<=n:
                    raise ValueError("invalid trigger count")
                if hits:
                    first,both = int(row["fast_next"]),int(row["fast_both"])
                    post = float(row["post2_ms"])
                    if not 0<=both<=first<=hits or not 0<post or not isfinite(post):
                        raise ValueError(f"invalid recovery statistics {mode}")
                    recovery[mode] = hits,first,both,post
                else:
                    recovery[mode] = 0,0,0,None
    candidate = "B" if "B" in groups["confirm"] else "E"
    runner = set(groups["repeat"])-{"F"}
    if (set(groups["screen"])!=set("MSBE")
            or set(groups["confirm"])!={"F","M",candidate,candidate.lower()}
            or "F" not in groups["repeat"] or len(runner)!=1
            or not runner.issubset({candidate,candidate.lower()})):
        raise ValueError("incomplete or inconsistent recovery comparisons")
    order = {"screen": "MSBE", "confirm": "FM"+candidate+candidate.lower(),
             "repeat": "F"+next(iter(runner))}
    return {s:{k:groups[s][k] for k in keys} for s,keys in order.items()},recovery


def label(ax, x, y, text, color=INK, bold=False, align="right"):
    rect = ax.get_position()
    ax.text((x-rect.x0)/rect.width,y,text,transform=ax.get_yaxis_transform(),
            va="center",ha=align,color=color,weight="bold" if bold else "normal")


def recovery_panel(fig, screen, recovery):
    fig.text(.034,.856,"01    Recovery after a slow solve",weight="bold",fontsize=14)
    fig.text(.963,.856,"Screening stage    /    Triggered groups only",ha="right",color=MUTED)
    fig.text(.034,.820,"Recovery means a solve took 100 ms or less. The two-solve median includes the intervention.",
             fontsize=11,color=MUTED)
    x0,width = .292,.268
    ax = fig.add_axes([x0,.594,width,.164])
    ax.spines[:].set_visible(False)
    ax.set(ylim=(3.5,-.5),xlim=(0,1),yticks=[])
    ax.set_xticks([0,.25,.5,.75,1],["0%","25%","50%","75%","100%"])
    ax.tick_params(length=0,pad=4,labelsize=9,colors=MUTED)
    ax.grid(axis="x",color=GRID,lw=.7)
    ax.set_axisbelow(True)
    for x,title in ((.034,"Policy"),(.251,"Triggered / all"),(.682,"Next solve"),
                    (.816,"Both solves"),(.963,"Next two (ms)")):
        fig.text(x,.773,title,weight="bold",ha="left" if x==.034 else "right")
    fig.text(x0,.773,"Both",color=TEAL,weight="bold")
    fig.text(x0+.061,.773,"+",color=MUTED)
    fig.text(x0+.085,.773,"Next only",color=BLUE,weight="bold")
    for i,(mode,(_,n)) in enumerate(screen.items()):
        k,a,b,post = recovery[mode]
        label(ax,.034,i,mode,COLORS[mode],True,"left")
        label(ax,.061,i,POLICY[mode],align="left")
        label(ax,.251,i,f"{k} / {n}")
        if k:
            ax.barh(i,1,color="#f1f5f8",height=.47)
            ax.barh(i,a/k,color=LIGHT,height=.47)
            ax.barh(i,b/k,color=TEAL,height=.47)
            label(ax,.682,i,f"{a}/{k}   {a/k:.0%}")
            label(ax,.816,i,f"{b}/{k}   {b/k:.0%}",TEAL,True)
            label(ax,.963,i,f"{post:.2f}")
        else:
            label(ax,x0+.5*width,i,"No triggers",MUTED,align="center")
            for x in (.682,.816,.963):
                label(ax,x,i,"—",MUTED)


def timing_panel(fig, groups):
    fig.text(.034,.516,"02    End-to-end time for six solves",weight="bold",fontsize=14)
    fig.text(.963,.516,"All groups, including those without a trigger",color=MUTED,ha="right")
    left,width = .338,.285
    ax = fig.add_axes([left,.110,width,.337])
    ax.spines[["top","left","right"]].set_visible(False)
    nrows = sum(map(len,groups.values()))+len(groups)-1
    ax.set(ylim=(nrows-.25,-.75),yticks=[],xlabel="Group time (ms)")
    ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.grid(axis="x",color=GRID,lw=.85)
    ax.tick_params(length=0,pad=5)
    ax.margins(x=.065)
    columns = (.034,.128,left,.713,.807,.896,.963)
    titles = ("Stage","Policy","P10 to P90 with median","P10","Median","P90","Groups")
    for x,title in zip(columns,titles,strict=True):
        fig.text(x,.465,title,weight="bold",ha="left" if x<=left else "right")
    start = 0
    for stage,items in groups.items():
        if start:
            ax.axhline(start-1,xmin=(columns[0]-left)/width,xmax=(columns[-1]-left)/width,
                       lw=1,color=GRID,clip_on=False)
        label(ax,.034,start,stage.title(),bold=True,align="left")
        for j,(mode,(q,n)) in enumerate(items.items()):
            y,color = start+j,COLORS[mode]
            label(ax,.128,y,mode,color,True,"left")
            label(ax,.155,y,POLICY[mode],color,align="left")
            ax.plot([q[0],q[2]],[y,y],lw=2,marker="|",ms=9,color=color)
            ax.scatter(q[1],y,s=65,color=color,edgecolor="white",zorder=3)
            for x,value in zip(columns[3:6],q,strict=True):
                label(ax,x,y,f"{value:.2f}",bold=x==columns[4])
            label(ax,.963,y,str(n))
        start += len(items)+1
    fig.text(.034,.050,"B and E react to one slow solve. Lowercase b and e require two consecutive slow solves.",
             color=MUTED,fontsize=10)
    fig.text(.034,.026,"Compare policies within each stage. Group time includes monitoring, synchronization, "
             "any rebinding and the return to layout A.",color=MUTED,fontsize=10)


def plot(directory, output):
    groups,recovery = load(directory)
    plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":INK,"ytick.color":INK,"axes.edgecolor":GRID})
    fig = plt.figure(figsize=(15,12))
    fig.text(.034,.944,"Heat2D   /   Natural recovery and placement changes",weight="bold",fontsize=21)
    fig.text(.034,.902,"Starting layout A     /     2048 × 2048 interior points     /     "
             "96 steps per solve     /     4 MPI ranks × 2 OpenMP threads",fontsize=12)
    recovery_panel(fig,groups["screen"],recovery)
    timing_panel(fig,groups)
    fig.savefig(output,dpi=140,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    plot(args.directory,args.output)
