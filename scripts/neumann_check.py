"""Check the Neumann CLI by balancing heat across nodal control-volume faces."""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np


def calculate(binary, n, steps, g):
    cmd = [binary, "pulse", str(n), str(steps), *map(str,g)]
    output = subprocess.check_output(cmd, text=True)
    rows = csv.reader(output.splitlines())
    if next(rows)!=["i","j","u"]:
        raise ValueError("field header")
    result = np.full((n+1,n+1),np.nan)
    for i,j,u in rows:
        if not (0<=int(i)<=n and 0<=int(j)<=n and np.isnan(result[int(j),int(i)])):
            raise ValueError("bad index")
        result[int(j),int(i)] = float(u)
    if not np.all(np.isfinite(result)):
        raise ValueError("incomplete or invalid field")
    return result


def balance(binary, n, steps, g):
    h, dt = 1/n, 1/(8*n*n)
    width = np.full(n+1,h)
    width[[0,-1]] *= 0.5
    area = np.outer(width,width)
    heat = np.zeros_like(area)
    heat[n//2,n//2] = h*h
    for _ in range(steps):
        u = heat/area
        # Each interior face transfers the same heat out of one cell and
        # into its neighbor. Outer faces get the specified normal derivative.
        fx = dt*width[:,None]*np.diff(u,axis=1)/h
        fy = dt*width[None,:]*np.diff(u,axis=0)/h
        heat[:,:-1] += fx
        heat[:,1:] -= fx
        heat[:-1,:] += fy
        heat[1:,:] -= fy
        heat[:,0] += dt*width*g[0]
        heat[:,-1] += dt*width*g[1]
        heat[0,:] += dt*width*g[2]
        heat[-1,:] += dt*width*g[3]
    field = calculate(binary,n,steps,g)
    total = np.sum(field*area)
    expected = h*h + dt*steps*sum(g)
    err = np.max(np.abs(field-heat/area))
    if not (err<1e-12 and abs(total-expected)<1e-12):
        raise ValueError(f"flux check failed: {err}, {total}, {expected}")
    return field,[n,steps,*g,expected,total,abs(total-expected),err]


def draw(fields, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from batch_plot import font
    plt.rcParams["font.family"] = font()
    fig = plt.figure(figsize=(12,6.8))
    ink, muted = "#17324a", "#44647c"
    fig.text(.05,.93,"相同的中心热脉冲，左壁持续供热会改变哪里？",
             fontsize=21, color=ink, weight="bold")
    fig.text(.05,.87,"33 × 33 节点    /    32 步    /    无量纲时间 1/256    /    两图共用温度色标",
             fontsize=12, color=muted)
    ymax = max(np.max(f) for f in fields)
    for i,(f,title) in enumerate(zip(fields,("四边绝热","左壁供热，其余三边绝热"),strict=True)):
        ax = fig.add_axes([.062+.412*i,.219,.335,.54])
        ax.set_title(title,fontsize=14,pad=12,color=ink)
        a = ax.pcolormesh(np.linspace(0,1,33),np.linspace(0,1,33),f,shading="nearest",
                          vmin=0,vmax=ymax,cmap="inferno")
        ax.set(xlabel="x",ylabel="y",xlim=(0,1),ylim=(0,1),aspect="equal")
        ax.tick_params(colors=muted)
        fig.text(.229+.412*i,.106, "左壁外法向温度梯度  "+("0" if i==0 else "+0.25"),
                 color=ink,fontsize=12,ha="center")
    fig.colorbar(a,cax=fig.add_axes([.86,.219,.018,.54]),label="无量纲温度")
    fig.text(.05,.032,"两例初始温度积分均为 1/1024。四边绝热时积分保持不变，左壁供热时积分增至 2/1024。",
             fontsize=11,color=muted)
    fig.savefig(output,dpi=150,facecolor="white")
    plt.close(fig)


def check(build, output, plot):
    output.mkdir(parents=True,exist_ok=True)
    binary = build/"heat2d_neumann"
    tests = [(32,32,(0,0,0,0)), (32,32,(0.25,0,0,0)),
             (13,17,(-1,2,0.3,-0.1)), (8,200,(1,-1,2,-2)), (2,1,(1,0,0,0))]
    values = [balance(binary,*spec) for spec in tests]
    with (output/"balance.csv").open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow("N steps left right bottom top expected integral balance_error max_field_error".split())
        writer.writerows(row for _,row in values)
    if plot:
        draw([field for field,_ in values[:2]],output/"neumann.png")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--plot",action="store_true")
    args = p.parse_args()
    check(args.build,args.output,args.plot)
