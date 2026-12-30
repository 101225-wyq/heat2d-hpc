"""Compare per-thread costs and timed solves for a fixed set of eight CPUs."""
import argparse
import csv
from math import isfinite
from pathlib import Path
from statistics import median, quantiles

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.ticker import MaxNLocator

from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
from position_run import CODES, mapping

CPUS = tuple(range(0,16,2))
ROLES = [(r,t) for t in range(2) for r in range(4)]


def load(directory):
    costs = {(r,t,c): [] for r,t in ROLES for c in CPUS}
    seen = set()
    with (directory/"census.csv").open(newline="") as source:
        for row in csv.DictReader(source):
            if row["stage"] != "cross":
                continue
            r,t,c = (int(row[k]) for k in ("rank","tid","cpu"))
            key = row["job"], int(row["rep"]), r, t
            value = float(row["ns_row"])/1000
            if (key in seen or (r,t,c) not in costs or not 0 < value or not isfinite(value)
                    or mapping(CPUS,row["code"])[2*r+t] != c):
                raise ValueError(f"invalid placement or timing {key}")
            costs[r,t,c].append(value)
            seen.add(key)
    if any(len(v) != 24 for v in costs.values()):
        raise ValueError("expected 24 observations for every rank, role and CPU")

    groups = {"screen": {}, "paired": {}, "fixed": {}, "repeat": {}}
    with (directory/"summary.csv").open(newline="") as source:
        for row in csv.DictReader(source):
            stage,code = row["stage"],row["code"]
            if stage not in groups:
                continue
            q = tuple(float(row[k]) for k in ("p10_ms","median_ms","p90_ms"))
            over,n = int(row["over100"]),int(row["n"])
            if (code in groups[stage] or not 0 < q[0] <= q[1] <= q[2] or
                    not isfinite(q[2]) or n<=0 or not 0<=over<=n):
                raise ValueError(f"invalid summary {stage} {code}")
            groups[stage][code] = q,over,n
    pair = set(groups["paired"])
    if (set(groups["screen"])!=set(CODES) or len(pair)!=2 or "A" not in pair or
            any(set(groups[k])!=pair for k in ("fixed","repeat"))):
        raise ValueError("incomplete or inconsistent comparison")
    return costs,groups


def heatmaps(fig, costs):
    fig.text(.034,.871,"01    Diagnostic runs   /   Compute time per row update",fontsize=14,weight="bold")
    fig.text(.963,.871,"24 samples per cell     /     µs per row",ha="right",color=MUTED)
    stats = (("Median",median),("P90",lambda v: quantiles(v,n=10,method="inclusive")[-1]))
    data = [[[f(costs[r,t,c]) for c in CPUS] for r,t in ROLES] for _,f in stats]
    bounds = [x for cells in data for row in cells for x in row]
    norm = Normalize(min(bounds),max(bounds))
    cmap = LinearSegmentedColormap.from_list("cost",["#f0f6fa","#b2d5e3","#5395b7","#154674"])
    for i,((name,_),cells) in enumerate(zip(stats,data,strict=True)):
        ax = fig.add_axes([.123+.428*i,.635,.412,.179])
        im = ax.imshow(cells,aspect="auto",cmap=cmap,norm=norm,interpolation="nearest")
        ax.set_title(f"{name}    /    Logical CPU",weight="bold",fontsize=11,pad=22)
        ax.set_xticks(range(8),CPUS)
        ax.xaxis.tick_top()
        ax.set_yticks([] if i else range(8),[] if i else [f"Rank {r}   {'worker' if t else 'primary'}" for r,t in ROLES])
        ax.tick_params(length=0,pad=6,labelsize=10)
        ax.spines[:].set_visible(False)
        ax.axhline(3.5,color="white",lw=2.7)
        for x in (1.5,3.5,5.5):
            ax.axvline(x,color="white",lw=1.4)
        for r,row in enumerate(cells):
            for c,v in enumerate(row):
                ax.text(c,r,f"{v:.2f}",ha="center",va="center",fontsize=10,
                        color="white" if norm(v)>.65 else INK)
    fig.text(.034,.600,"Each rank uses both CPUs of a pair. Darker cells indicate slower computation.",
             color=MUTED,fontsize=10)
    bar = fig.colorbar(im,cax=fig.add_axes([.652,.602,.311,.010]),orientation="horizontal")
    bar.locator = MaxNLocator(nbins=6)
    bar.update_ticks()
    bar.ax.tick_params(length=0,labelsize=9,pad=4)


def timings(fig, groups):
    fig.text(.034,.545,"02    Timed runs   /   Whole-solve elapsed time",fontsize=14,weight="bold")
    fig.text(.963,.545,"Primary CPUs listed in MPI rank order     /     0, 1, 2, 3",ha="right",color=MUTED)
    left,width = .319,.307
    ax = fig.add_axes([left,.103,width,.390])
    ax.spines[["top","left","right"]].set_visible(False)
    nrows = sum(len(v) for v in groups.values())+len(groups)-1
    ax.set(ylim=(nrows-.25,-.75),yticks=[],xlabel="Solve time (ms)")
    ax.set_axisbelow(True)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.tick_params(length=0,pad=5)
    ax.grid(axis="x",lw=.8,color=GRID)
    ax.axvline(100,color=RUST,ls="--",lw=1)
    ax.margins(x=.06)
    columns = (.034,.117,.177,left,.689,.772,.852,.963)
    titles = ("Stage","Map","Primary CPUs","P10 to P90 with median","P10","Median","P90",">100 ms")
    for x,title in zip(columns,titles,strict=True):
        fig.text(x,.508,title,weight="bold",ha="left" if x<=left else "right")

    def label(x,y,text,color=INK,bold=False):
        ax.text((x-left)/width,y,text,transform=ax.get_yaxis_transform(),va="center",
                ha="left" if x<left else "right",color=color,weight="bold" if bold else "normal")

    start = 0
    for stage,group in groups.items():
        if start:
            ax.axhline(start-1,xmin=(columns[0]-left)/width,xmax=(columns[-1]-left)/width,
                       color=GRID,lw=1,clip_on=False)
        label(columns[0],start,stage.title(),bold=True)
        for j,code in enumerate(sorted(group)):
            y = start+j
            q,over,n = group[code]
            color = BLUE if code=="A" else TEAL if code in groups["paired"] else MUTED
            label(columns[1],y,code,color,True)
            label(columns[2],y,", ".join(map(str,mapping(CPUS,code)[::2])),color)
            ax.plot([q[0],q[2]],[y,y],color=color,lw=2,marker="|",ms=9)
            ax.scatter(q[1],y,color=color,edgecolor="white",s=68,zorder=3)
            for x,v in zip(columns[4:7],q,strict=True):
                label(x,y,f"{v:.2f}",bold=stage!="screen")
            label(columns[-1],y,f"{over} / {n}")
        start += len(group)+1
    fig.text(.034,.054,"A is the reference. B–D rotate rank pairs by 1–3 places. "
             "E–H swap primary and worker CPUs within each pair, then rotate by 0–3 places.",
             fontsize=10,color=MUTED)
    fig.text(.034,.030,"Compare each candidate with A in the same stage. "
             "The dashed line marks 100 ms. Warmups are excluded.",fontsize=10,color=MUTED)


def plot(directory, output):
    costs,groups = load(directory)
    plt.rcParams.update({"font.size":11,"text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":INK,"ytick.color":INK,"axes.edgecolor":GRID})
    fig = plt.figure(figsize=(15,15))
    fig.text(.034,.949,"Heat2D   /   MPI rank placement and OpenMP thread roles",fontsize=21,weight="bold")
    fig.text(.034,.912,"Fixed front CPU set     /     2048 × 2048 interior points     /     96 steps     /     "
             "4 MPI ranks × 2 OpenMP threads     /     8-step blocks",fontsize=12)
    heatmaps(fig,costs)
    timings(fig,groups)
    fig.savefig(output,dpi=140,facecolor="white")
    plt.close(fig)


def traces(directory, output):
    """Show the longest >100 ms sequence from each single-factor experiment."""
    with (directory/"runs.csv").open(newline="") as f:
        runs = list(csv.DictReader(f))
    with (directory/"census.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    fig = plt.figure(figsize=(14,7.8))
    fig.text(.048,.915,"Heat2D   /   Which thread is running on the slow CPU?",weight="bold",fontsize=20)
    fig.text(.048,.856,"Longest run above 100 ms in each diagnostic. Columns follow solve order. "
             "Rows keep the same logical CPU.",fontsize=11,color=MUTED)
    cmap = LinearSegmentedColormap.from_list("row_cost",["#f2f6fa","#dae7ef","#ecb491","#b74623","#812610"])
    scale = Normalize(2,6,clip=True)
    for phase,title,left,width in (("rotate","Move MPI ranks",.09,.472),("flip","Swap thread roles",.655,.293)):
        run = max((r for r in runs if r["stage"]==phase),key=lambda r:int(r["length"]),default=None)
        if run is None:
            fig.text(left,.77,title,weight="bold",fontsize=13)
            fig.text(left,.55,"No solve above 100 ms",color=MUTED)
            continue
        seq = range(int(run["start"]),int(run["end"])+1)
        job = run["job"]
        data = {(int(t["cpu"]),int(t["rep"])):t for t in rows
                if t["stage"]==phase and t["job"]==job and int(t["rep"]) in seq}
        costs = [[float(data[c,i]["ns_row"])/1000 for i in seq] for c in CPUS]
        ax = fig.add_axes([left,.298,width,.36])
        ax.imshow(costs,cmap=cmap,norm=scale,aspect="auto")
        fig.text(left,.77,title+"    /    job "+job,weight="bold",fontsize=13)
        ax.set_yticks(range(len(CPUS)),[f"CPU {c}" for c in CPUS])
        ax.set_xticks(range(len(seq)),[f"{i}  {data[0,i]['code']}" for i in seq])
        ax.xaxis.tick_top()
        ax.set_xlabel("Solve number and map",fontsize=10,color=MUTED,labelpad=8)
        ax.xaxis.set_label_position("top")
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=6,labelsize=10)
        for y,c in enumerate(CPUS):
            for x,i in enumerate(seq):
                t = data[c,i]
                ax.text(x,y,t["rank"]+("W" if t["tid"]=="1" else "P"),ha="center",va="center",
                        weight="bold",fontsize=10,color="white" if costs[y][x]>4.55 else INK)
        for y in range(1,8):
            ax.axhline(y-.5,color="white",lw=.9)
        for x in range(1,len(seq)):
            ax.axvline(x-.5,color="white",lw=1.6 if run["codes"][x]!=run["codes"][x-1] else .6)
        for x,i in enumerate(seq):
            ax.text(x,8.28,f"{float(data[0,i]['ms']):.0f}",ha="center",va="center",fontsize=10)
        ax.text(-.72,8.28,"ms",ha="right",va="center",fontsize=10,color=MUTED)
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=scale,cmap=cmap),cax=fig.add_axes([.09,.141,.322,.019]),orientation="horizontal",ticks=range(2,7))
    bar.ax.tick_params(length=0,labelsize=10)
    bar.set_label("Compute time per row update (µs)",fontsize=10)
    fig.text(.476,.153,"Cell labels show MPI rank and OpenMP role.",weight="bold",fontsize=11)
    fig.text(.476,.106,"P = primary thread     W = worker thread",fontsize=11,color=MUTED)
    fig.text(.09,.026,"2048 × 2048 interior points    /    96 steps    /    4 ranks × 2 threads    /    "
             "Whole-solve time below each column",fontsize=10,color=MUTED)
    fig.savefig(output,dpi=126,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--traces",type=Path)
    args = parser.parse_args()
    plot(args.directory,args.output)
    if args.traces:
        traces(args.directory,args.traces)
