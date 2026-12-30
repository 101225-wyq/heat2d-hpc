"""Plot the two direct campaigns and paired job intervals from the replay tables."""
import argparse
from math import isclose, isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, TEAL
from mixed_factor_report import EFFECTS, METRICS, MODES, PHASES, SUMMARY, contrasts
from mixed_wave_plot import read
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

SERIES = (("首批", BLUE, "o"), ("复测", TEAL, "D"))
KEYS = ("cut","face","both","interaction","main_cut","main_face")
LABELS = ("只开切口行","只开水平边","两项同开","交互项","切口行平均贡献","水平边平均贡献")


def load(folder):
    times, ranges = {}, {}
    for r in read(folder/"summary.csv",SUMMARY):
        key = r["phase"],r["mode"]
        med,tail = float(r["median_ms"]),float(r["p90_ms"])
        if (key in times or not 0 < med <= tail or not isfinite(tail)
                or (int(r["jobs"]),int(r["solves"]))!=(60,480)
                or not 0 <= float(r["max_error"]) <= 1e-12):
            raise ValueError(f"invalid timing: {key}")
        times[key] = med,tail
    if set(times)!={(p,m) for p in PHASES for m in MODES}:
        raise ValueError("missing or unknown phase or mode")
    for r in read(folder/"effects.csv",EFFECTS):
        phase,metric,effect = key = r["phase"],r["metric"],r["effect"]
        q = [times[phase,m][METRICS.index(metric)] for m in MODES]
        base = q[0] if effect.endswith("_vs_direct") else q[1]
        lo,value,hi = (float(r[k]) for k in ("low_pct","pct","high_pct"))
        if (key in ranges or not all(isfinite(x) for x in (lo,value,hi)) or lo>hi
                or not isclose(value,100*contrasts(*q)[effect]/base,abs_tol=1e-8)):
            raise ValueError(f"inconsistent effect: {key}")
        ranges[key] = lo,value,hi
    return times,ranges


def plot(folder,output):
    times,ranges = load(folder)
    plt.rcParams.update({"font.family":font(), "axes.unicode_minus":False})
    fig = plt.figure(figsize=(14,9))
    def note(x,y,text,size=12,weight="normal",color=INK):
        fig.text(x,y,text,fontsize=size,color=color,weight=weight,va="center")

    note(.04,.95,"切口行向量化与水平边界优化",22,"bold")
    note(.04,.901,"DRNR   /   257 × 257 节点   /   96 步   /   4 MPI × 2 OpenMP   /   每批每版 480 次",12,color=MUTED)
    fig.legend([Line2D([],[],color=c,marker=m,lw=0,markersize=9) for _,c,m in SERIES],
               [s for s,_,_ in SERIES],loc="center right",bbox_to_anchor=(.955,.94),
               ncol=2,fontsize=13,frameon=False,handletextpad=.2)
    for col,metric in enumerate(METRICS):
        left = .145+.489*col
        name = ("中位耗时","P90 耗时")[col]
        note(left,.836,name+"  /  ms     越小越好",14,"bold")
        note(left,.487,"相对 direct-wide 的节省量  /  %",14,"bold")
        for bottom,labels,height in ((.588,MODES,.21),(.153,LABELS,.295)):
            top = labels==MODES
            ax = fig.add_axes([left,bottom,.31,height])
            ax.set(ylim=(len(labels)-.5,-.5),yticks=range(len(labels)),yticklabels=labels)
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0,labelsize=11,colors=INK,pad=8)
            ax.tick_params(axis="x",labelsize=10,colors=MUTED)
            ax.set_axisbelow(True)
            ax.grid(axis="x",color=GRID,lw=.8)
            if not top:
                ax.axvline(0,color=MUTED,lw=1.25)
                ax.axhspan(3.5,5.5,color="#eff5f8",zorder=-2)
            for j,phase in enumerate(PHASES):
                _,color,marker = SERIES[j]
                for i,label in enumerate(labels):
                    y = i+(-.175 if j==0 else .175)
                    if top:
                        value = times[phase,label][col]
                        text = f"{value:.3f}"
                    else:
                        lo,value,hi = ranges[phase,metric,KEYS[i]]
                        ax.hlines(y,lo,hi,color=color,lw=1.8)
                        text = f"{value:+.2f}"
                    ax.scatter(value,y,color=color,s=39,marker=marker,zorder=3)
                    ax.text(1.04,y,text,transform=ax.get_yaxis_transform(),color=color,
                            fontsize=10.5,va="center")
            ax.margins(x=.075)
    note(.04,.079,"横线为按 MPI 作业配对重采样的 95% 区间。正值表示节省时间，负值表示变慢。",11,color=MUTED)
    note(.04,.043,"交互项 = 同开节省 − 两次单开节省之和。平均贡献已各计入一半交互项，两者合计等于同开节省。",11,color=MUTED)
    output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(output,dpi=145)
    plt.close(fig)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    plot(args.folder,args.output)
