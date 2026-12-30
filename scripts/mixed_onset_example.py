"""Recreate the documented example directly from archived timestamps."""
import argparse
import csv
import gzip
from pathlib import Path

from batch_plot import font
from front_plot import BLUE, GRID, INK, MUTED, RUST, TEAL
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from mixed_onset_report import EVENTS, MODES, crossing, follow, samples


def example(folder):
    source = folder/"first-probe"
    def select(r):
        return r["job"]=="14" and r["slot"]=="6"
    with (source/"records.csv").open(newline="") as f:
        trial, = [r for r in csv.DictReader(f) if select(r)]
    with gzip.open(source/"steps.csv.gz","rt",newline="") as f:
        rows = [[r[k] for k in EVENTS] for r in csv.DictReader(f) if select(r)]
    run = samples(iter(rows),14,6,MODES[0],4,float(trial["advance_s"]))
    label,event = crossing(run.frames,20)
    if (len(rows)!=64 or label!="cross" or event.step!=48 or event.late!=1
            or event.early!=3 or trial["mode"]!=MODES[0]):
        raise ValueError("expected the archived first-probe example at job 14, slot 6")
    return run.frames[:4],list(follow(MODES[0],run,event))


def plot(folder,output):
    (_,a,b,c),edges = example(folder)
    plt.rcParams.update({"font.family":font(), "axes.unicode_minus":False})
    fig = plt.figure(figsize=(13.8,7.2))
    ax = fig.add_axes([.174,.255,.785,.50])
    def label(y,s,size=12,color=MUTED):
        fig.text(.04,y,s,fontsize=size,va="center",color=color)
    label(.94,"一次晚到如何传到相邻进程",20,INK)
    label(.874,"原发送顺序   /   首批诊断作业 14   /   第 6 次求解   /   横轴为距本次采样起点的微秒数")
    palette = [(BLUE,"到达同步点前的工作"),(TEAL,"同伴独立行计算"),
               ("#eca546","等待同伴到达"),(RUST,"接收等待中对端尚未发起发送的时段"),
               ("#abbdcf","其余接收等待")]
    fig.legend(handles=[Patch(color=k,label=v) for k,v in palette],loc="center left",
               bbox_to_anchor=(.031,.806),frameon=False,ncol=5,fontsize=10.5,labelcolor=INK)
    ax.set(xlim=(15,77),ylim=(-.72,3.9),yticks=[3,2,1,0],
           yticklabels=["rank 1 同伴  ·  47 步","rank 1 主线程  ·  47–48 步",
                        "rank 0 主线程  ·  48 步","rank 2 主线程  ·  48 步"])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=10,colors=INK,labelsize=11)
    ax.grid(axis="x",color=GRID,linewidth=.7)
    ax.set_axisbelow(True)
    def bar(y,left,right,index,text=""):
        ax.barh(y,(right-left)/1000,left=left/1000,height=.43,color=palette[index][0])
        if text:
            ax.text((left+right)/2000,y,text,ha="center",va="center",fontsize=11,
                    color=INK if index==2 else "white")
    def duration(ns):
        return f"{ns/1000:.3f} µs"
    p = a.events[1]
    bar(3,p.peer_begin_ns,p.peer_arrive_ns,1,duration(p.peer_arrive_ns-p.peer_begin_ns))
    bar(2,p.begin_ns,p.arrive_ns,0,"47 步")
    bar(2,p.arrive_ns,p.peer_arrive_ns,2,duration(p.peer_arrive_ns-p.arrive_ns))
    q = b.events[1]
    bar(2,q.begin_ns,q.arrive_ns,0,"48 步")
    for y,link in zip((1,0),edges,strict=True):
        rank = link[1]
        e = b.events[rank]
        bound = b.posts[1][link[2]-1]
        bar(y,e.begin_ns,e.ready_ns,0)
        bar(y,e.ready_ns,bound,3,duration(bound-e.ready_ns))
        bar(y,bound,e.received_ns,4)
        bar(y,e.received_ns,e.arrive_ns,0)
        ax.plot([bound/1000]*2,[y+.22,1.79],ls="--",lw=1,color=RUST)
    for i,y in ((1,2),(0,1),(2,0)):
        t = c.events[i].begin_ns/1000
        ax.scatter(t,y,marker="|",s=410,color=INK,zorder=4)
        ax.text(t+.45,y,f"49 步起点 {t:.3f}",color=INK,va="center",fontsize=10)
    ax.text(15.1,3.62,"µs",fontsize=11,color=MUTED)
    label(.135,"虚线标出 rank 1 两次发送各自最早可能的起点。邻居在红色区间里已经进入接收等待计时。",12,INK)
    label(.069,"仅画出相关线程与步骤。条形以程序外部时间戳为界，包含打点和可能的暂停。图中没有测量网络传输时延。",11)
    fig.savefig(output,dpi=145)
    plt.close(fig)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    plot(args.folder,args.output)
