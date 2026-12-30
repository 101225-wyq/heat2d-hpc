"""Draw two times of the same boundary problem and the separate eigenmode check."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from batch_plot import font


def plot(binary, directory, solve):
    plt.rcParams.update({"font.family":font(),"axes.unicode_minus":False})
    ink,muted = "#16314a","#536b7c"
    n,dt = 32,1/8192
    faces = [(2,100),(8,10),(0,0),(3,30)]
    coord = np.linspace(0,1,n+1)
    snapshots = [(step,solve(binary,n,step,dt,60,faces)) for step in (64,1024)]
    with (directory/"convergence.csv").open() as f:
        rows = list(csv.DictReader(f))
    mesh = np.array([int(r["N"]) for r in rows])
    maximum = np.array([float(r["max_error"]) for r in rows])
    l2 = np.array([float(r["l2_error"]) for r in rows])
    fig = plt.figure(figsize=(15,6.7),facecolor="white")
    def label(x,y,s,size,color=ink,**kw):
        fig.text(x,y,s,fontsize=size,color=color,va="center",**kw)
    label(.047,.925,"Robin 对流换热    /    边界温度随时间变化",21,weight="bold")
    label(.047,.814,"01   同一块平板的两个时刻",15,weight="bold")
    label(.047,.757,"初温 60    ·    左侧热流体 100    ·    右侧冷流体 10    ·    上方流体 30    ·    下壁绝热",11,muted)
    for col,(step,field) in enumerate(snapshots):
        x = .052+col*.278
        ax = fig.add_axes([x,.221,.239,.51])
        im = ax.pcolormesh(coord,coord,field,cmap="coolwarm",shading="nearest",vmin=10,vmax=100)
        ax.set(xlim=(0,1),ylim=(0,1),aspect="equal",xticks=[0,.5,1],yticks=[0,.5,1])
        ax.tick_params(colors=muted,labelsize=10)
        if col==0:
            ax.set_ylabel("y",rotation=0,labelpad=10)
        label(x+.12,.125,f"t = {step*dt:.7g}     /     {step} 步",12,ha="center")
    fig.colorbar(im,cax=fig.add_axes([.586,.221,.011,.51]),label="无量纲温度")
    label(.682,.814,"02   独立解析算例的误差",15,weight="bold")
    label(.682,.757,"固定 t = 1/16，时间步长与网格间距平方成正比",11,muted)
    ax = fig.add_axes([.721,.222,.245,.47])
    ax.set_yscale("log")
    ax.set_xscale("log",base=2)
    ax.set_xticks(mesh,[str(i) for i in mesh])
    ax.plot(mesh,maximum,"o-",label="最大误差",color="#215e98",lw=2)
    ax.plot(mesh,l2,"s-",label="加权 L2",color="#078074",lw=2)
    ax.plot(mesh,2*maximum[0]*(mesh[0]/mesh)**2,"--",label="二阶参考",color="#b56618")
    ax.grid(alpha=.25)
    ax.legend(loc="upper right",frameon=False,fontsize=10)
    ax.tick_params(colors=muted,labelsize=10)
    ax.set_xlabel("每轴区间数 N",labelpad=6)
    label(.047,.046,"左图和中图共用色标，横轴为 x。四边换热系数按左、右、下、上依次为 2、8、0、3。",10,muted)
    label(.682,.046,f"末级观测阶   最大误差 {float(rows[-1]['order_max']):.5f}    /    L2 {float(rows[-1]['order_l2']):.5f}",11,muted)
    fig.savefig(directory/"robin.png",dpi=135)
    plt.close(fig)
