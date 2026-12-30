"""Plot confirmation runs only. Positive percentages denote shorter advances."""
import argparse
from math import isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
from mixed_split_report import HEADERS, INCUMBENT, ROWS
from mixed_split_run import GRID as MODES
from mixed_wave_plot import read
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BATCHES = (("first","首批",BLUE), ("repeat","复测",TEAL))
METRICS = (("median","中位耗时"),("p90","P90"))


def load(folder):
    locked = (folder/"choice.txt").read_text().strip()
    if locked not in MODES[:-1]:
        raise ValueError("invalid selection")
    data = {}
    for row in read(folder/"savings.csv",HEADERS["savings"]):
        if row["baseline"]!=INCUMBENT:
            continue
        key = row["phase"],row["metric"],row["mode"]
        vals = tuple(float(row[k]) for k in ("pct","low_pct","high_pct"))
        if key in data or not all(map(isfinite,vals)) or vals[1]>vals[2]:
            raise ValueError("invalid estimate")
        data[key] = vals
    expected = {(p,m,g) for p,_,_ in BATCHES for m,_ in METRICS for g in MODES[:-1]}
    if set(data)!=expected:
        raise ValueError("incomplete grid")
    return locked,data


def plot(folder,output):
    locked,data = load(folder)
    plt.rcParams.update({"font.family":font(),"axes.unicode_minus":False})
    fig = plt.figure(figsize=(13,6.9))
    def label(x,y,text,size=11,color=INK,bold=False):
        fig.text(x,y,text,fontsize=size,color=color,va="center",
                 weight="bold" if bold else "normal")
    def pair(mode):
        return f"({mode[8]}, {mode[11]})"
    label(.045,.945,"固定 MPI 轮询次数后，行分配对推进耗时的影响",19,bold=True)
    label(.045,.886,"DRNR   /   257 × 257 节点   /   96 步   /   4 进程 × 2 线程   /   每组每批 264 次求解   /   每次 576 次 MPI_Test",11,MUTED)
    label(.045,.806,"相对 (8, 8) 节省的时间 (%)",13,bold=True)
    label(.316,.806,"行 = 内侧移交行数     列 = 外侧移交行数",11,MUTED)
    label(.643,.806,"正值更快",11,TEAL,True)
    label(.736,.806,"负值更慢",11,RUST,True)
    label(.827,.806,f"框选候选 {pair(locked)}",11,BLUE,True)
    peak = max(abs(x[0]) for x in data.values()) or 1
    for k,(metric,title) in enumerate(METRICS):
        for j,(phase,batch,color) in enumerate(BATCHES):
            ax = fig.add_axes([.063+k*.482+j*.232,.441,.196,.235])
            ax.set(xlim=(0,3),ylim=(3,0),xticks=[.5,1.5,2.5],yticks=[.5,1.5,2.5])
            ax.set_xticklabels(ROWS)
            ax.set_yticklabels(ROWS)
            ax.xaxis.tick_top()
            ax.tick_params(length=0,colors=MUTED,labelsize=10)
            ax.set_title(f"{title}  ·  {batch}",pad=8,color=INK,fontsize=12)
            ax.spines[:].set_visible(False)
            for index,mode in enumerate(MODES):
                y,x = divmod(index,3)
                ref = mode==INCUMBENT
                value = 0 if ref else data[phase,metric,mode][0]
                tone = TEAL if value>0 else RUST
                ax.add_patch(Rectangle((x,y),1,1,fc=GRID if ref else tone,ec="white",
                                       lw=2,alpha=.45 if ref else .055+.25*abs(value)/peak))
                if mode==locked:
                    ax.add_patch(Rectangle((x+.025,y+.04),.95,.92,fill=False,ec=BLUE,lw=2))
                ax.text(x+.5,y+.5,"参照" if ref else f"{value:+.2f}",color=INK,
                        ha="center",va="center",fontsize=11)
    label(.045,.366,f"候选 {pair(locked)} 相对 (8, 8) 的节省比例与 95% 区间",13,bold=True)
    label(.625,.366,"分时段重抽完整 MPI 作业，配对复算 3,000 次",10,MUTED)
    lower = min(min(v) for (p,m,g),v in data.items() if g==locked)
    upper = max(max(v) for (p,m,g),v in data.items() if g==locked)
    bound = 5*(1+int(max(abs(lower),abs(upper))//5))
    for k,(metric,title) in enumerate(METRICS):
        ax = fig.add_axes([.105+k*.482,.13,.335,.132])
        ax.set(xlim=(-bound,bound),ylim=(-.5,1.5),yticks=(1,0))
        ax.set_yticklabels([b for _,b,_ in BATCHES])
        ax.set_xticks([i*bound/2 for i in range(-2,3)])
        ax.tick_params(length=0,colors=MUTED,labelsize=10)
        ax.set_title(title,fontsize=11,color=INK,pad=2)
        ax.spines[:].set_visible(False)
        ax.grid(axis="x",color=GRID,lw=.8)
        ax.axvline(0,color=INK,lw=1.1)
        for j,(phase,_,color) in enumerate(BATCHES):
            v,lo,hi = data[phase,metric,locked]
            ax.plot([lo,hi],[1-j]*2,"|-",color=color,lw=2)
            ax.plot(v,1-j,"o",color=color,ms=7)
            ax.text(1.03,1-j,f"{v:+.2f}%",transform=ax.get_yaxis_transform(),
                    va="center",color=color,fontsize=10)
    label(.045,.039,"筛选批只用于选定候选。图中两批均为独立复测，分位数按每次推进中最慢进程的用时计算。",10,MUTED)
    fig.savefig(output,dpi=145)
    plt.close(fig)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    plot(args.folder,args.output)
