# 混合边界的 OpenMP 与 MPI 实现

**H61～H62 · 2026-12-27 · 12c701f**　左、右、下、上四面均可独立指定恒温 D、外法向温度梯度 N、对流换热 R。三个后端共享[角点公式、单调性步长上限与固定端热量定义](mixed.md)。本轮实现单独的 OpenMP 和 MPI 后端，原 `heat2d_hybrid` 仍限定零 Dirichlet 条件。后续的[混合边界联合并行入口](mixed-hybrid.md)单独编译。

**关键结论**　MPI 的 Halo 必须带上左右壁的温度。只传内部列时，3×3 节点的全恒温测试仍会通过，右壁需要演化的算例却在一步后就产生 5 个温度单位的误差。下面的实验可以重现这个差别。

## 从干净目录运行

Ubuntu 24.04 中用普通用户，在项目根目录执行。需要 C++17、CMake ≥3.22、Ninja、OpenMP、MPI 开发文件及 4 个进程槽、Python ≥3.10。选用一个尚未配置过的构建目录。

```bash
set -e
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 4
ctest --test-dir "$b" -R '^mixed_' --no-tests=error --output-on-failure
```

使用相同的 `uniform`、`limit` 和 `verify` 参数，只有 MPI 的 rank 0 打印结果。以下 Bash 命令比较两个角点和侧壁都在分区首末行上的极小算例，再对比四档解析解误差表。

```bash
export OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE
args=(uniform 2 1 0.03125 20 D:40 R:2:0 N:4 R:2:10)
"$b/heat2d_mixed"     "${args[@]}" > "$b/serial-wall.csv"
"$b/heat2d_mixed_omp" "${args[@]}" > "$b/omp-wall.csv"
mpirun -n 3 "$b/heat2d_mixed_mpi" "${args[@]}" > "$b/mpi-wall.csv"
cmp "$b/serial-wall.csv" "$b/omp-wall.csv"
cmp "$b/serial-wall.csv" "$b/mpi-wall.csv"
"$b/heat2d_mixed" verify > "$b/serial-eigen.csv"
"$b/heat2d_mixed_omp" verify > "$b/omp-eigen.csv"
mpirun -n 4 "$b/heat2d_mixed_mpi" verify > "$b/mpi-eigen.csv"
cmp "$b/serial-eigen.csv" "$b/omp-eigen.csv"
cmp "$b/serial-eigen.csv" "$b/mpi-eigen.csv"
```

本机四个 `cmp` 均无输出。跨平台请核对全场绝对误差、收敛阶与热量残差，内部浮点操作次序或输出尾数可能变化。仅启用一个并行选项也能单独构建相应入口。`OMP_NUM_THREADS` 控制线程数，`mpirun -n` 控制进程数。`N` 为每轴区间数，MPI 进程数不得超过 $N+1$ 行。原零温边界的 `heat2d_mpi` 仍按 $N-1$ 个内部行分区。

## 物理边界与分区交界

### 三个后端如何共享公式

[参数准备](../src/mixed.cpp) 把四面条件预处理为 [MixedStep](../src/mixed_step.hpp)，保存扩散数、边界增量和固定温度。先检查参数、步长及恒温角点的一致性，后投影当前层。零步也投影，保留备用层。所有后端调用 [wall_row](../src/wall_sweep.hpp)。传入这一行的内存地址、**全局行号**和总物理行数，只有全局首末行使用上下壁公式。左右壁则在每条拥有行上处理。

固定角点直接复制旧值，其他角点从同一个旧层读取两个方向的温度。由于模板、网格和物理边界没有变化，[串行稳定条件](mixed.md) 原样适用。进程切口没有附加的热阻、对流系数或步长约束。

### OpenMP 的同步

[advance_mixed_omp](../src/mixed_omp.cpp) 在一个并行区内按行静态分工。各线程的指针变量私有，实际温度数组共享。每步 `omp for` 末尾的隐式屏障确保所有行已经写完。随后各线程只交换自己的两个指针。退出并行区后，若步数为奇数才交换一次 `Field` 的缓冲区。不能在此去掉逐步屏障，否则邻行可能还在写入就被下一步读取。接口返回实际线程数，测试据此检查线程配置。

### MPI 的行号与通信

[MixedSlab](../include/heat2d/mixed_mpi.hpp) 在 `MPI_COMM_WORLD` 上集体使用。各进程以相同的全局节点数构造对象，`scatter` 从 rank 0 分发两层，`advance` 可重复调用，`gather` 收回两层。根进程提供全局 `Field`，其余进程传 `nullptr`。常规 `uniform` 只在根进程分配全场。小型 `verify` 另广播最终场，以便各进程执行相同断言。

[分区](../src/mpi_domain.hpp) 采用 `RowSet::all`，总行数除以进程数，余数按 rank 从小到大分配。以 7 行、3 个进程为例，$j=0$ 在下壁。各进程的局部数组第 0 行和最后一行留给 Halo。

| rank | 拥有的全局行 | 对应局部行 | 较小 j 方向 Halo | 较大 j 方向 Halo |
|---:|---|---|---|---|
| 0 | 0、1、2 | 1、2、3 | 不读取 | 全局行 3 |
| 1 | 3、4 | 1、2 | 全局行 2 | 全局行 5 |
| 2 | 5、6 | 1、2 | 全局行 4 | 不读取 |

[推进代码](../src/mixed_mpi.cpp) 在集体调用开始时检查各 rank 的几何、步数和参数一致性。初次分发与最终汇集使用 `MPI_Scatterv`、`MPI_Gatherv`，计数包含两侧壁列，跳过 Halo。每步两次 `MPI_Sendrecv` 交换旧层首尾整行。一个进程只拥有一行时，两次发送都读取同一拥有行，两个接收位置仍然不同。物理端点用 `MPI_PROC_NULL`，该方向的接收区不参与模板。真正的域外虚拟点由边界公式消去。

以 rank 1 收到的全局行 2 为例，更新全局行 3 的左壁时，法向使用左壁 N 或 R 公式，切向中心差分读取全局行 2、3、4 的**同一侧壁列**。若该列固定为 D 则不推进。把局部首行误判为物理下壁或者截掉接收行的端点都会算错。

### 故障对照

```bash
python3 -B tests/mixed_halo.py "$b" > "$b/halo.csv"
cmp "$b/halo.csv" evidence/mixed-parallel/halo.csv
```

[试验脚本](../tests/mixed_halo.py) 仅在临时目录中用 `mpicxx` 编译一份短行交换版本，把每个收发区间从整行改成内部列。需要上面的默认静态库构建。正式程序和源文件保持原样。3 个 rank 各拥有一行。两种布局都从自由节点温度 20 开始，$\Delta x=\Delta y=0.5$，$\Delta t=0.03125$。

| 检查对象 | 串行与完整 Halo | 省略两端后的 Halo |
|---|---:|---:|
| DDDD 四边均为 20，全部节点 | 20 | 20 |
| DRNR 右下角 | 15.5 | 10.5 |
| DRNR 右壁中点 | 15.0 | 10.0 |
| DRNR 右上角 | 12.5 | 7.5 |

[逐点数据](../evidence/mixed-parallel/halo.csv) 中，漏传位置保留初始的 0。中点的两个邻点各少 20，误差为 $-(1/8)(20+20)=-5$。两个角点沿 y 方向使用两倍的内邻点权重，也少了 $2(1/8)\times20=5$。左壁固定，内部列完整，所以其余节点没有差异。

## 正确性与热量收支

[并行测试](../tests/mixed_parallel.cpp) 用 1～4 线程、1～4 进程分别验证。每组都先检查 81 种边型排列，在两种高度的 8 列网格上推进 0、1、2、17 步。取各自单调性上限，在第一处分区切口两侧设置不同的侧壁热点。覆盖非整除、单行、奇偶步、备用层非零、超限一个浮点间隔、恒温冲突，以及进程之间参数不一致等情形。每次检查当前层与备用层，零步时备用层应保持初值。双层的最大绝对差均要求不超过 $10^{-12}$。

| 验证 | 实测结果 |
|---|---|
| 每种后端和工作单元数 | $81\times2\times4+3\times201=1251$ 对温度场，含 3 个热量算例的初始投影和 200 次推进 |
| 8 组共 10008 对场 | 相对串行的两层最大绝对差均为 0 |
| 8 组共 4800 个热量步 | 最大单步残差 $3.48\times10^{-15}$，最大累计残差 $2.39\times10^{-14}$ |
| 解析解 | N=16、32、64、128，至 $t=1/16$。三个后端与[串行存档](../evidence/mixed/convergence.csv)一致，最大误差和加权 L₂ 末阶分别为 2.00012、2.00049 |
| 计时算例 | 288 次求解均检查第 95 和第 96 步，最大绝对差为 0 |

[热量核验](../tests/mixed_heat.hpp) 用 $6\times4$ 区间的矩形，$\Delta x=0.25,\Delta y=0.125,\alpha=0.5,k=2$。三个工况依次固定左壁、下壁、左壁与下壁。先固定边界再记初始热量。每步从实际并行结果取得旧层和新层，以旧层独立求出向外功率，不用串行的功率替代。验证

$$
E^{n+1}-E^n+\Delta t(P_D^n+P_N^n+P_R^n)=0,
\qquad
E^n=(k/\alpha)\sum_{ij}w_{x,i}w_{y,j}T^n_{ij}.
$$

**进程交界是内部面。** 切口两侧沿 y 的导热量分别为 $k w_x(T_{j+1}-T_j)/\Delta y$ 及其相反数，两者相消。切口在左右壁的端点处，$w_x$ 为半个网格。权重只由物理位置决定。只有物理边界参与向外功率计算，恒温装置的反力热流还要补偿固定角点相邻的半段 N 或 R 通量，详见[串行推导](mixed.md)。MPI 测试在根进程汇集拥有行后计算全域收支，Halo 从未积分，也未在计时循环中逐步汇集。单步和从起点到每一步的累计残差限值分别为 $10^{-12}$、$10^{-11}$。

[验证日志](../evidence/mixed-parallel/validation.log) 包括双层误差、热量残差、单独启用两个后端的构建，以及干净 Git 快照重建。启用 SIMD 的构建用于回归，混合边界使用通用五点模板。ASan + UBSan 检查关闭泄漏检测，未运行 ThreadSanitizer。

## 四种布局的性能

![两档工作集的串行、OpenMP、MPI 中位数、P90 和配对加速比](../evidence/mixed-parallel/performance.png)

单机 WSL2、Ubuntu 24.04、Ryzen 9 8945HX、Windows 平衡模式。GCC 13.3、Open MPI 4.1.6，Release `-O3 -DNDEBUG -ffp-contract=off`，未启用专用 SIMD 内核。串行用逻辑 CPU 0。4 个 OpenMP 线程和 4 个 MPI 进程分别绑定到逻辑 CPU 0、2、4、6，属于四个不同的 WSL 可见核心，每个样本检查亲和性。[环境](../evidence/mixed-parallel/environment.txt) 与[启动前负载](../evidence/mixed-parallel/load.csv) 可查。

[计时驱动](../tools/mixed_bench.cpp) 采用单位方形，$\alpha=k=1$，相同初值 $20+40\sin(\pi x)\sin(\pi y)$，步长 $\Delta t=1/(8N^2)$。下表按左、右、下、上排列，N 表示外法向温度梯度。

| 布局 | 左 | 右 | 下 | 上 |
|---|---|---|---|---|
| DDDD | D:20 | D:20 | D:20 | D:20 |
| NNNN | N:2 | N:-4 | N:4 | N:-1 |
| RRRR | R:2:40 | R:2:0 | R:2:30 | R:2:10 |
| DRNR | D:20 | R:2:0 | N:4 | R:2:10 |

[采集脚本](../scripts/mixed_parallel_run.py) 在 12 个区组内按种子 61 打乱全部六种后端排列，每种排列出现两次。每区组的三个后端按相同顺序运行 8 个算例，交替网格先后并轮换首个布局。每次启动前采样 0.4 秒，要求所选 CPU 的平均忙碌率不超过 5%、最高不超过 25%。36 次启动前实测平均忙碌率的最大值约 1.22%、单核峰值约 4.88%。这项筛查无法排除计时期间的宿主负载或抢占。

每个算例先热身 8 步，恢复同一初值，再测 96 步。串行和 OpenMP 用 `steady_clock`，MPI 在起始屏障后用 `MPI_Wtime`，取各 rank 耗时的最大值。计时包括推进调用内的参数检查、初始投影、OpenMP 团队进入退出或 MPI Halo 交换。进程启动、初值生成与分发、结果汇集、双层核验均在计时外。**本表反映推进性能，不能直接代表短算例端到端加速比。**

| 每轴区间 | 布局 | 串行 ms | 4 线程 ms | 4 进程 ms | OpenMP 加速比 | MPI 加速比 |
|---:|---|---:|---:|---:|---:|---:|
| 256 | DDDD | 8.392 | 2.301 | 2.424 | 3.71× | 3.42× |
| 256 | NNNN | 8.723 | 2.297 | 2.389 | 3.58× | 3.53× |
| 256 | RRRR | 8.615 | 2.378 | 2.666 | 3.59× | 3.47× |
| 256 | DRNR | 8.459 | 2.451 | 2.574 | 3.54× | 3.31× |
| 1024 | DDDD | 157.820 | 41.741 | 41.191 | 3.91× | 3.91× |
| 1024 | NNNN | 166.629 | 41.671 | 42.099 | 4.04× | 4.04× |
| 1024 | RRRR | 170.364 | 42.272 | 41.673 | 4.08× | 4.04× |
| 1024 | DRNR | 172.332 | 42.199 | 41.769 | 3.82× | 4.01× |

耗时列取 12 个样本的中位数。加速比先在区组内相除再取中位数，直接用表中两列相除会略有差别。P90 在排序后第 $0.9(12-1)$ 个位置按零起始下标线性插值。参见[原始计时](../evidence/mixed-parallel/records.csv)和[统计表](../evidence/mixed-parallel/summary.csv)。

- 256 区间的 DRNR，OpenMP 与 MPI 的 P90 为 3.006、3.618 ms。相对于同后端 DDDD 的配对耗时中位比为 1.091、1.067。MPI 的 RRRR 比 DDDD 慢 12.4%，12 个区组中有 10 个较慢。
- 1024 区间的 DRNR，OpenMP 与 MPI 的 P90 为 47.407、48.639 ms。两者的中位耗时只差约 0.43 ms。逐区组比较，两个后端各快 6 次。小幅高于 4 的配对加速比也有波动，未取得足以归因于缓存或频率的硬件证据。
- 单步边界节点占比 $4N/(N+1)^2$ 从约 1.55% 降为 0.39%。同一网格的所有布局交换相同大小的行。4 进程有 3 个切口，每步两个方向共发送 $6(N+1)$ 个 double，通信量随边长线性增长，内点数随边长平方增长。大网格更容易摊薄边界、通信和同步成本。不同布局改变了边界计算和温度场，不能把耗时差全部归给通信。

## 重放数据与独立复测

以下第一组命令只读存档。`--plot` 需要 Matplotlib、NumPy 和中文字体。去掉该选项可仅用 Python 标准库重算统计表。脚本验证记录完整性、排列、计时有效性和两层误差。[回归测试](../tests/mixed_records.py) 还会故意构造缺行和异常值。

```bash
python3 -B tests/mixed_records.py -v
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_parallel_report.py \
  evidence/mixed-parallel/records.csv "$b/replay" --plot
```

重新计时需要 Linux、Open MPI、`taskset`、两个后端同时开启及四个不同的可用核心。先运行上面的测试，等待其他重负载结束。每次采集使用新目录，参数 `--cpus` 可改为本机可用的逻辑 CPU 编号。程序按每组 4 个工作单元设计。

```bash
out=$(mktemp -d "$b/experiment.XXXXXX")/mixed
python3 -B scripts/mixed_parallel_run.py "$b" "$out" --cpus 0 2 4 6 --blocks 12
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_parallel_report.py \
  "$out/records.csv" "$out" --plot
```

复现时先验收两层误差和热量收支，再比较耗时的中位数、P90 与区组配对结果。MPI + OpenMP 联合运行见[八核固定资源对照](mixed-hybrid.md)。尚未测多节点网络或物性随温度变化的案例。
