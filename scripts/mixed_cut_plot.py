"""Uninstrumented solve times and separate sparse cut/barrier diagnostics."""
import argparse
from math import isclose, isfinite
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, TEAL
from mixed_cut_run import MODES, PHASES
from mixed_wave_plot import read
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ORDER = (*MODES[1:], MODES[0])  # factorial cells first, then redistribution
SERIES = (("首批", BLUE, "o"), ("复测", TEAL, "D"))
# Convert the two-thread sum to a per-thread mean. Both wait until first exit.
PARTS = (("before_us", "等接收前", "#346693"),
         ("recv_us", "等接收", "#87bbde"),
         ("exposed_us", "切口计算", "#e48b2b"),
         ("after_us", "切口后至到达", "#8966a6"),
         ("early_us", "主线程早到", "#188775"),
         ("common_us", "到齐至首退", "#485664"),
         ("exit_us", "首退至末退", "#bcc8d1"))
STATS = (("wait_us", "屏障总计"), ("done_us", "切口完成"),
         ("cut_us", "切口段"), ("main_last_pct", "主线程晚到"))


def parts(row):
    return [row[k] if k=="common_us" else row[k]/2 for k,_,_ in PARTS]


def load(folder):
    times, events = {}, {}
    for r in read(folder/"summary.csv","phase mode jobs solves median_ms p90_ms max_error".split()):
        key = r["phase"],r["mode"]
        p50,p90 = float(r["median_ms"]),float(r["p90_ms"])
        if (key in times or not 0 < p50 <= p90 or not isfinite(p90)
                or int(r["solves"]) < int(r["jobs"]) or int(r["jobs"]) <= 0
                or not 0 <= float(r["max_error"]) <= 1e-12):
            raise ValueError(f"invalid plain measurement: {key}")
        times[key] = p50,p90
    fields = [k for k,_,_ in PARTS]+[k for k,_ in STATS]
    for r in read(folder/"timing.csv",["phase","mode","rank","samples",*fields]):
        if r["rank"]!="all":
            continue
        key = r["phase"],r["mode"]
        e = {k:float(r[k]) for k in fields}
        if (key in events or int(r["samples"])<=0 or e["main_last_pct"]>100
                or not all(isfinite(x) and x>=0 for x in e.values())
                or e["exposed_us"]>e["cut_us"] or e["cut_us"]>e["done_us"]
                or not isclose(sum(parts(e)),e["wait_us"],abs_tol=3e-6)):
            raise ValueError(f"invalid barrier breakdown: {key}")
        events[key] = e
    if times.keys()!=events.keys() or set(times)!={(p,m) for p in PHASES for m in ORDER}:
        raise ValueError("missing or unexpected mode or phase")
    return times, events


def figure(times, events):
    plt.rcParams.update({"font.family":font(), "axes.unicode_minus":False})
    fig = plt.figure(figsize=(14,10))

    def note(x,y,s,size=11,color=MUTED,bold=False):
        fig.text(x,y,s,fontsize=size,color=color,weight="bold" if bold else "normal",va="center")

    def panel(left,bottom,width,height):
        ax = fig.add_axes([left,bottom,width,height])
        ax.set(ylim=(4.51,-.51),yticks=range(5),yticklabels=ORDER)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,labelsize=11,colors=INK,pad=9)
        ax.tick_params(axis="x",labelsize=10,colors=MUTED)
        ax.set_axisbelow(True)
        ax.grid(axis="x",color=GRID,lw=.8)
        return ax

    note(.035,.951,"切口行计算与线程屏障等待",22,INK,True)
    note(.035,.904,"DRNR   /   257 × 257 节点   /   96 步   /   4 MPI × 2 OpenMP   /   每 16 行检查接收进展")
    fig.legend([Line2D([],[],marker=m,color=c,markersize=8,lw=0) for _,c,m in SERIES],
               [s for s,_,_ in SERIES],loc="center right",bbox_to_anchor=(.965,.947),
               ncol=2,fontsize=12,frameon=False,handletextpad=.25)
    for j,title in enumerate(("中位耗时","P90 耗时")):
        left = .149+.49*j
        note(left,.845,"无采样   /   "+title+"  (ms)",14,INK,True)
        ax = panel(left,.576,.279,.235)
        for p,(label,color,mark) in zip(PHASES,SERIES):
            for i,m in enumerate(ORDER):
                y = i+(-.19 if p==PHASES[0] else .19)
                x = times[p,m][j]
                ax.scatter(x,y,color=color,s=42,marker=mark,zorder=3)
                ax.text(1.05,y,f"{x:.3f}",transform=ax.get_yaxis_transform(),color=color,
                        fontsize=10.5,va="center")
        ax.margins(x=.07)

    note(.035,.5,"每 8 步采样   /   平均每线程屏障历时分解  (µs)",14,INK,True)
    fig.legend([Patch(color=c) for _,_,c in PARTS],[s for _,s,_ in PARTS],
               loc="center left",bbox_to_anchor=(.028,.454),ncol=7,handlelength=1.1,
               handletextpad=.45,columnspacing=1.55,frameon=False,labelcolor=INK,fontsize=11)
    ax = panel(.166,.134,.452,.258)
    ax.tick_params(axis="y",pad=42)
    widths = (1.12,1.30,1.47,1.65)
    for x,(_,name) in zip(widths,STATS):
        ax.text(x,1.065,name,ha="center",va="center",color=INK,weight="bold",
                fontsize=10.5,transform=ax.transAxes)
    for i,m in enumerate(ORDER):
        for p,(label,color,_) in zip(PHASES,SERIES):
            e = events[p,m]
            y = i+(-.19 if p==PHASES[0] else .19)
            coords = ax.get_yaxis_transform()
            ax.text(-.025,y,label,transform=coords,ha="right",va="center",color=color,fontsize=10)
            left = 0
            for value,(_,_,shade) in zip(parts(e),PARTS):
                ax.barh(y,value,left=left,height=.30,color=shade)
                left += value
            for x,(key,_) in zip(widths,STATS):
                text = f"{e[key]:.1f}%" if key.endswith("_pct") else f"{e[key]:.2f}"
                ax.text(x,y,text,transform=coords,va="center",ha="center",color=color,fontsize=10.5)
    note(.035,.067,"下图按全部进程与采样步取均值。前四段拆分同伴先到的等待，橙色仅计与切口计算重合的部分。")
    note(.035,.034,"右表时间单位为 µs。切口完成从主线程本步开始计，切口段从接收返回计。晚到比例按主线程与同伴的到达时刻比较。")
    return fig


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    fig = figure(*load(args.folder))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(args.output,dpi=145)
    plt.close(fig)
