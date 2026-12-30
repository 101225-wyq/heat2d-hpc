"""Run the live Heat2D interview checks with an existing OpenMP + MPI build."""
import argparse
import csv
import math
import os
from pathlib import Path
import subprocess
import sys

TOL = 1e-12


def run(command, columns):
    result = subprocess.run(command, check=True, text=True, stdout=subprocess.PIPE,
                            stdin=subprocess.DEVNULL, timeout=30,
                            env=dict(os.environ, OMP_NUM_THREADS="2", OMP_DYNAMIC="false",
                                     OMP_THREAD_LIMIT="2"))
    rows = csv.reader(result.stdout.splitlines(), strict=True)
    if next(rows, []) != columns.split(","):
        raise ValueError(f"{command[0]} 输出表头有误")
    return list(rows)


def field(command, kind, n, steps):
    rows = run([*command, kind, str(n), str(steps), str(1 / (8 * n * n))], "i,j,u")
    if len(rows) != (n + 1)**2:
        raise ValueError(f"{command[0]} 输出节点数有误")
    values = []
    for k, (i, j, u) in enumerate(rows):
        x, y, value = int(i), int(j), float(u)
        if (y, x) != divmod(k, n + 1) or not math.isfinite(value):
            raise ValueError(f"{command[0]} 节点 {k} 的坐标或温度有误")
        if (x in (0, n) or y in (0, n)) and value != 0:
            raise ValueError(f"{command[0]} 零边界失效")
        values.append(value)
    return values


def compare(label, actual, expected):
    error = max(abs(a - b) for a, b in zip(actual, expected, strict=True))
    if not error <= TOL:
        raise ValueError(f"{label} 最大差 {error:.3e} 超过 {TOL:g}")
    return error


def pulse(solver):
    u = field([solver], "pulse", 4, 1)
    expected = [0.0] * 25
    expected[12] = 0.5
    for k in (7, 11, 13, 17):
        expected[k] = 0.125
    compare("脉冲", u, expected)
    print(f"1  脉冲单步  5×5 节点  Δt = 1/128  中心 {u[12]:g}  四邻各 {u[7]:g}  其余为 0")


def convergence(solver):
    rows = run([solver, "verify"], "N,steps,dt,time,max_error,order")
    print("\n2  正弦解析解  Δt = h²/8  终止时刻 1/64")
    print("   区间数    步数      最大绝对误差    观测阶")
    previous = None
    for n, row in zip((16, 32, 64, 128), rows, strict=True):
        size, steps, dt, end, error, order = row
        error = float(error)
        if (int(size) != n or int(steps) != n*n//8 or float(dt) != 1/(8*n*n)
                or float(end) != 1/64 or not 0 < error < math.inf):
            raise ValueError(f"N={n} 的网格、时间或误差有误")
        display = "-"
        if previous is not None:
            observed = math.log2(previous / error)
            if not (1.9 <= observed <= 2.1 and math.isclose(observed, float(order))):
                raise ValueError(f"N={n} 的观测阶有误")
            display = f"{observed:.6f}"
        print(f"   {n:6}    {int(steps):4}      {error:.6e}    {display}")
        previous = error


def parallel(build, steps):
    n = 32
    print(f"\n3  正弦全场  33×33 节点  Δt = 1/8192  {steps} 步  t = {steps/8192:.13g}", flush=True)
    serial = field([build / "heat2d_solve"], "sine", n, steps)
    # Discrete amplification per step at rx = ry = 1/8, independent of the C++ loops.
    amplitude = math.cos(math.pi / (2*n))**(2*steps)
    mode = [math.sin(math.pi*i/n) for i in range(n+1)]
    compare("串行与离散正弦模态", serial, (amplitude*x*y for y in mode for x in mode))
    omp = field([build / "heat2d_omp"], "sine", n, steps)
    mpi = field(["mpirun", "-n", "3", build / "heat2d_mpi", "--exchange", "overlap"],
                "sine", n, steps)
    print(f"   串行中心温度 {serial[len(serial)//2]:.9g}  逐点比较阈值 {TOL:g}")
    print(f"   OpenMP  2 线程                       对串行最大差 {compare('OpenMP', omp, serial):g}")
    print(f"   MPI     3 进程  overlap  11/10/10 行  对串行最大差 {compare('MPI', mpi, serial):g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Heat2D 现场数值验证")
    parser.add_argument("build", type=Path, help="已编译 OpenMP 与 MPI 的构建目录")
    parser.add_argument("--steps", type=int, default=128, help="第 3 项的正弦推进步数，默认 128")
    args = parser.parse_args()
    if not 1 <= args.steps <= 8192:
        parser.error("--steps 必须为 1 至 8192 的整数，终止时刻不超过 1")
    build = args.build.resolve()
    try:
        pulse(build / "heat2d_solve")
        convergence(build / "heat2d_solve")
        parallel(build, args.steps)
    except (OSError, subprocess.SubprocessError, ValueError, csv.Error) as error:
        sys.exit(f"演示失败  {error}")
    print("\n三项验证均通过")
