# Neumann 边界 · 从绝热壁到指定热流

**2026-12-26 · H56**　串行节点网格现可分别给四边指定恒定外法向温度导数。`heat2d_neumann` 可独立运行，原有 `heat2d_solve`、OpenMP 与 MPI 求解入口仍使用零 Dirichlet 边界。该入口要求四边全为 Neumann，未接入混合边界或随时间变化的热流。给定环境温度和换热系数时使用独立的 [Robin 入口](robin.md)。同时指定不同类型时用[混合边界入口](mixed.md)。

![同一脉冲初值，四边绝热与左侧持续供热的对照](../evidence/neumann/neumann.png)

两图都有一个中心温度为 1 的脉冲，其余初温为零。区间数 N=32，共 33×33 个节点，步长 Δt=h²/8，32 步后 t=1/256。左图四边绝热，温度场在扩散，温度积分保持 1/1024。右图只在左壁指定 g=+0.25，热量从左侧流入。此时积分增加 0.25×1×(1/256)=1/1024，达到初始值的两倍。这是无量纲教学算例，温度积分乘以恒定体积热容和厚度才对应有量纲热量。

## 编译和运行

从项目根目录运行，C++17 串行内核不依赖 MPI、OpenMP 或 Python。

```bash
(
  set -e
  b=build-serial
  cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DHEAT2D_MPI=OFF -DHEAT2D_OPENMP=OFF
  cmake --build "$b" -j 4
  ctest --test-dir "$b" --no-tests=error --output-on-failure
  "$b/heat2d_neumann" verify
  "$b/heat2d_neumann" pulse 2 1 1 0 0 0
  "$b/heat2d_neumann" pulse 32 32 0.25 0 0 0 >"$b/heated.csv"
)
```

命令格式为 `pulse N STEPS LEFT RIGHT BOTTOM TOP`。N 为每轴区间数，取 2～8192，步数为非负整数。单位方形，α=1，初始脉冲点为 `(⌊N/2⌋,⌊N/2⌋)`，输出 `i,j,u`。`j=0` 对应下边。输入的四个数分别是左、右、下、上边的外法向导数 `g=∂T/∂n`。按 Fourier 定律，若约定向外热流密度为正，则 `q_out=−k g`。导热系数 k>0 时，g>0 表示向域内供热，g=0 表示绝热。不要把 W/m² 的热流密度直接当作梯度输入。

[接口](../include/heat2d/neumann.hpp)还允许矩形网格和不等间距 dx、dy，例如

```cpp
heat2d::Field field(8, 5);
heat2d::advance_neumann(field, 17, 2.0, 1.0/512, 0.25, 0.125,
                         {-2.0, 5.5, -3.0, 2.5});
```

这里以零初值运行，物性参数依次为 α、Δt，接着是 dx、dy。若要设置任意初值，在调用前写入 `field.exchange_data()` 指向的当前层，包括边界节点。每步交换双缓冲，调用后重新获取指针。上述接口只接收一份间距参数，内部据此构造 `Diffusion` 并检查显式稳定条件 `rₓ+rᵧ≤1/2`。

## 关键实现

[串行实现](../src/neumann.cpp)继续使用前向 Euler 和五点中心差分。内点复用 [update_row](../include/heat2d/solver.hpp)，边界温度与内部一起演化。以左壁为例，外法向指向负 x 方向。引入一个域外虚拟点（ghost point），按外法向取中心差分，

```text
g_left ≈ (T_ghost − T_1)/(2Δx)
T_ghost = T_1 + 2Δx g_left
rₓ (T_ghost − 2T_0 + T_1) = 2rₓ (T_1 − T_0 + Δx g_left)
```

右壁改用其左侧内点，外法向定义使公式中的梯度项仍为正号。上下壁同理。角点同时累加两个方向的贡献。所有更新都从同一旧层读取，写完才交换。该路径直接消去虚拟点，无需给 Field 增添额外一圈存储。

## 三种互补的检查

1. **能手算的一步与多项式精确解。** [3×3 节点脉冲](../evidence/neumann/pulse.csv)取左壁 g=1，其他三边为零，一步后左边中点为 0.375，右边中点为 0.25。[C++ 测试](../tests/neumann_tests.cpp)还在 8×5 节点矩形上取 α=2，用 `T=x²−y²/2+2x+3y+2t` 检查四条非零梯度边、所有角点及前一层。此多项式可由差分格式精确推进。测试同时检查零步、奇偶步、临界稳定步长、非法间距与非有限输入。
2. **独立热量收支。** 梯形权重在内点、边、角分别为 1、1/2、1/4。记 Q 为加权温度积分，每步应满足 `ΔQ=αΔt[Ly(g_left+g_right)+Lx(g_bottom+g_top)]`。[Python 复算](../scripts/neumann_check.py)按控制体的公共面逐对传热，对同一内部面一加一减，并在外表面施加指定通量。五个算例含零通量、非零净输入、净输入为零但各边有交换的情形。[结果](../evidence/neumann/balance.csv)全场最大绝对差 4.44×10⁻¹⁶，积分最大误差 6.94×10⁻¹⁸，阈值均为 10⁻¹²。
3. **光滑瞬态解的收敛性。** [verify](../src/neumann_cli.cpp)采用下式，四边外导数为 (−1,3,0.25,0.75)。二次项满足扩散方程，余弦项的边界导数为零。离散精确解使用同一多项式，余弦振幅由单步放大因子 G 的幂代替连续衰减。这样能分开检查程序实现误差与离散误差。

```text
T(x,y,t) = 1+x²+y²/2+x−y/4+3t+exp(−5π²t) cos(πx) cos(2πy)
G = 1 − 0.5 [ sin²(π/(2N)) + sin²(π/N) ]
```

固定终止时间 1/64，Δt=h²/8，见[原始收敛表](../evidence/neumann/convergence.csv)。

| 每轴区间数 | 时间步数 | 连续解最大误差 | 离散解最大误差 | 观测阶 |
|---:|---:|---:|---:|---:|
| 16 | 32 | 3.951×10⁻⁴ | 1.33×10⁻¹⁵ | — |
| 32 | 128 | 9.989×10⁻⁵ | 3.33×10⁻¹⁵ | 1.98369 |
| 64 | 512 | 2.504×10⁻⁵ | 4.00×10⁻¹⁵ | 1.99601 |
| 128 | 2048 | 6.265×10⁻⁶ | 3.73×10⁻¹⁴ | 1.99901 |

这是空间与时间联合加密的观测阶。前向 Euler 的时间精度仍是一阶。此算例的收敛结果不直接推广到非光滑输入或其他边界离散。

## 复算积分与图

安装 NumPy 可复核五个算例，加 `--plot` 还需要 Matplotlib 与中文字体。WSL 可使用微软雅黑，Linux 可用 Noto Sans CJK。

```bash
~/.venvs/science/bin/python -B scripts/neumann_check.py build-serial build-serial/flux --plot
cat build-serial/flux/balance.csv
```

[构建与验证日志](../evidence/hybrid-init/validation.log)同时记录本轮的 H55 与 H56。后续 H57～H58 把 `edge` 提取到[共享遍历](../src/wall_sweep.hpp)，新增[串行 Robin 边界与步长验证](robin.md)。
