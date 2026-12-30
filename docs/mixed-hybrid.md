# 八核上如何划分进程和线程 · 混合边界的 MPI + OpenMP 实测

**2026-12-27 · H63～H64 · 代码 30c6222**　`heat2d_mixed_hybrid` 支持四条边独立选择 Dirichlet（D，恒温）、Neumann（N，外法向温度梯度）和 Robin（R，对流）。继续使用常物性、无热源、均匀矩形网格和显式双缓冲。四边参数各自恒定。下文所有组合均按 **MPI 进程数 × 每进程 OpenMP 线程数** 书写。

## 最小复现

在 Ubuntu 24.04 项目根目录执行，需 C++17、CMake ≥3.22、Ninja、OpenMP、Open MPI、Python ≥3.10 及至少 4 个 MPI 进程槽。每个进程使用相同的 `OMP_NUM_THREADS`。`--bind-to none` 避免启动器把整个线程组压在一个核心上。性能驱动另行固定每个线程的 CPU。

```bash
set -e
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 4
ctest --test-dir "$b" -R '^mixed_' --no-tests=error --output-on-failure
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE
args=(uniform 2 1 0.03125 20 D:40 R:2:0 N:4 R:2:10)
"$b/heat2d_mixed" "${args[@]}" > "$b/serial.csv"
mpirun --bind-to none -n 3 "$b/heat2d_mixed_hybrid" "${args[@]}" > "$b/hybrid.csv"
cmp "$b/serial.csv" "$b/hybrid.csv"
mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" verify > "$b/hybrid-eigen.csv"
cmp evidence/mixed/convergence.csv "$b/hybrid-eigen.csv"
```

第一个例子只有 3 行，每个 MPI 进程分到 1 行，第二个线程分到 0 行，也必须参加同步。输出中右下角、右壁中点、右上角分别为 15.5、15、12.5。两个 `cmp` 在本机均应无输出。`limit`、`uniform` 和 `verify` 的输入约定见[串行说明](mixed.md)。新入口与原有专用于零 Dirichlet 的 `heat2d_hybrid` 分开编译。

## 物理边界、交换与同步

[分区与双层分发](../src/mixed_mpi.cpp) 沿用[独立 MPI 路径](mixed-parallel.md)，把所有物理行分给进程，前几个进程各多拿一行余数。进程内再次均分连续行，余数给前几个线程。唯一决定上下壁的是**全局行号**。左右壁的旧值必须随行一起交换。所有进程先检查步数、线程数、边界参数和网格一致性，再按同一[步长上限](mixed.md)推进。恒温投影只写拥有行，在第一次交换前生效。

[联合内核](../src/mixed_hybrid.cpp) 每次调用只建立一次线程组。要求主线程在并行区外进入 [advance_mixed_hybrid](../include/heat2d/mixed_hybrid.hpp)，MPI 初始化至少提供 `MPI_THREAD_FUNNELED`。这允许多线程计算，MPI 调用由初始化 MPI 的那条线程执行。

1. 各 rank 的线程 0 检查实际团队大小并集体确认，固定恒温节点，屏障后所有线程看到相同的旧层。参数无效或团队大小不符时不改写温度。
2. 有相邻进程时，线程 0 用两次 `MPI_Sendrecv` 收发**旧层**完整行。多线程进程在这里做一次屏障，避免其他线程读取尚未接收的 Halo。单进程没有这次通信和屏障。
3. 每个线程只写自己拥有的行。[共享行公式](../src/wall_sweep.hpp) 按全局行识别物理角点。进程内部的线程切口通过共享的旧层数组读取相邻行，无需复制。MPI 切口从 Halo 读取。
4. 多线程在步末屏障等待该进程的新层全部完成。每条线程交换私有指针，奇数步退出后统一调整一次 `Field`。这样下一次交换发出的边缘行不会混入上一时间层。`8×1` 每个 rank 只有一个线程，跳过两类逐步线程屏障。

这里使用阻塞式交换和静态分行，便于直接观察通信和等待。没有启用零温求解器中的八步分块、动态换位或自适应调度。

## 数值验收

[联合测试](../tests/mixed_parallel.cpp) 覆盖 1×8、2×4、3×2、4×2、4×1 和 8×1。常规 CTest 用前五种，8×1 在具备 8 个 MPI 槽的机器另跑。多出的 3×2、4×1 用于非整除和退化路径核验。单行、多行、空线程、跨切口热点、恒温冲突、超限一个浮点间隔、进程之间参数不一致和零步投影均有测试。

```bash
OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE mpirun --bind-to none -n 8 "$b/mixed_hybrid_tests"
```

- 每种配置先测全部 81 种边型排列、两种高度、0/1/2/17 步，再测 3 组非稳态热量算例的 201 个状态，加上 6 次开启诊断的连续推进。每次均核对当前层与备用层，$6(81\times2\times4+3\times201+6)=7542$ 对场。相对串行最大绝对差 0，限值 $10^{-12}$。
- [旧层功率积分](../tests/mixed_heat.hpp) 用恒温、指定梯度和对流三项，恒温端反力含相邻边的半段通量补偿。每种配置 3 例、每例 200 步，共 3600 步。取 $\alpha=0.5,k=2,\Delta x=0.25,\Delta y=0.125$，各例按单调性上限运行。一般为 7×5 节点，8×1 使用 7×9 节点以确保各进程拥有物理行。最大单步残差 $5.14\times10^{-15}$，最大累计残差 $2.39\times10^{-14}$，分别小于 $10^{-12}$ 和 $10^{-11}$。
- [二维光滑解析解](mixed.md) 从每轴 16 个区间加密至 128 个区间，终点 $t=1/16$，步长随网格间距平方缩小。最大误差、加权 L₂ 的末阶为 2.00012、2.00049。此为联合细化结果，时间积分仍为一阶。

### 为什么再核对每个线程的热量

同一切口两侧的热通量方向相反，只看全域总量可能漏掉局部差错。额外的 13 列算例左壁梯度 −2，右壁对流系数 8、环境温度 60，上下绝热。分别用很薄的分区和 $2PT+1$ 行（P 个进程、每进程 T 个线程），依次推进 1、6、17 步。每次调用后单独核对最后一步的每个非空线程子域。

令子域为 $B$，旧温度为 $T^n$，$w_{x,i}$ 为 x 方向控制体宽度，在左右壁减半。每条内部水平切口的向外功率为

$$
P_{\rm cut}^n=\sum_i \frac{k w_{x,i}}{\Delta y}
\big(T_{i,j}^n-T_{i,j_{\rm neighbor}}^n\big).
$$

只在存在相邻子域时加入该项，单行子域可能同时有上下两条切口。用汇集后的实际双层场按独立分行公式重建每个子域，核对 $E_B^{n+1}-E_B^n+\Delta t(P_{\rm wall}^n+\sum P_{\rm cut}^n)$。201 次非空子域核验的最大绝对残差小于 $3.10\times10^{-15}$。Halo 不计入储热。全域和子域的独立积分均在测试中执行，性能循环中没有逐步汇集。


## 八核固定资源对照

同一套联合代码在 `1×8` 退化为单进程多线程，在 `8×1` 退化为多进程单线程。两端仍经过统一的参数检查、分发与线程组入口。这里比较相同资源怎样分配，不用旧版独立后端的计时作分母。

- [本机环境](../evidence/mixed-hybrid/environment.txt) 为 Ryzen 9 8945HX、WSL2 Ubuntu 24.04、G++ 13.3、Open MPI 4.1.6。Release `-O3 -DNDEBUG -ffp-contract=off`，关闭项目 SIMD 选项。取 WSL 拓扑中不同核心的 CPU 0、2、4、6、8、10、12、14，按 rank 再按线程编号分配。禁用动态团队，设置 `OMP_WAIT_POLICY=ACTIVE`。用 `sched_setaffinity` 逐线程绑核，在两次推进前和结束后检查。
- [用例](../tools/mixed_cases.hpp) 在单位正方形上使用每轴 $N=256,1024$ 个区间，实际为 $(N+1)^2$ 个节点。初温 $20+40\sin(\pi x)\sin(\pi y)$，$\alpha=k=1$，$\Delta t=1/(8N^2)$。各推 96 步，同一网格的终止时间相同。两个规模的物理终止时间不同，不用它们估计收敛阶。
- [作业顺序](../scripts/mixed_hybrid_run.py) 分 12 个区组，每组依次独立启动 4 个 MPI 作业，每作业跑 2 个规模 × 5 种布局。各配置在每个位置出现 3 次，组内每对有方向的相邻配置也出现 3 次。组内共用算例顺序，组间轮换、反向。每次启动前观察 0.4 s，8 核平均忙占比不超过 5%，单核不超过 25%。48 次均首次达标，实际最高分别为 1.22% 和 5.00%。这无法排除运行中的宿主负载和频率变化。
- [计时实现](../tools/mixed_hybrid_bench.cpp) 每个算例预热 8 步。常规、诊断两次均重新分发同一初值，6 组先诊断、6 组先常规。计时后逐点比较串行第 96 和 95 步。480 次常规与 480 次诊断的两层最大绝对差均为 0。串行参考、预热和核验均不计入推进时间。

| 布局 | 左 | 右 | 下 | 上 |
|---|---|---|---|---|
| DDDD | D 20 | D 20 | D 20 | D 20 |
| NNNN | N 2 | N −4 | N 4 | N −1 |
| RRRR | R (2,40) | R (2,0) | R (2,30) | R (2,10) |
| DRNR | D 20 | R (2,0) | N 4 | R (2,10) |
| RNDR | R (2,10) | N 4 | D 20 | R (2,0) |

R 的两个参数依次为换热系数和环境温度。最后两行把同一物理问题逆时针旋转 90°，恒温面由左壁移至下壁，分区方向保持不变。[额外的旋转核验](../tests/mixed_rotation.py) 使用均匀初温 25、33 个区间、96 步。把 $(i,j)$ 与 $(N-j,i)$ 对应，四种配置对原布局串行场的[最大误差](../evidence/mixed-hybrid/rotation-check.csv)均为 $3.55\times10^{-15}$，阈值 $10^{-12}$。

### 先看未插桩的推进时间

下表为每格 12 次的**中位数 / P90**，单位 ms，粗体取该行最小中位数。每次先取最慢 rank 的推进时间，包含参数检查、建立和退出线程组、投影、交换与 96 步更新。P90 用排序后第 10 与 11 个样本之间的线性插值，权重分别为 0.1 和 0.9。12 次只够描述这批样本，尾部分位数仍易波动。

| 每轴区间 | 布局 | 1×8 | 2×4 | 4×2 | 8×1 |
|---:|---|---:|---:|---:|---:|
| 256 | DDDD | 2.58 / 3.64 | 3.22 / 3.41 | **2.55 / 4.29** | 2.74 / 3.65 |
| 256 | NNNN | 2.43 / 2.99 | 3.20 / 4.00 | 3.09 / 5.16 | **2.08 / 3.48** |
| 256 | RRRR | **2.54 / 3.51** | 3.29 / 3.78 | 3.60 / 4.51 | 2.85 / 4.76 |
| 256 | DRNR | 2.58 / 3.86 | 2.48 / 4.12 | 2.91 / 3.61 | **2.36 / 3.65** |
| 256 | RNDR | **2.46 / 3.18** | 2.92 / 4.00 | 3.48 / 5.23 | 2.83 / 3.75 |
| 1024 | DDDD | 38.26 / 49.34 | 38.49 / 49.85 | **35.82 / 47.88** | 37.94 / 51.27 |
| 1024 | NNNN | 38.87 / 46.05 | 44.28 / 68.45 | **35.60 / 45.22** | 38.00 / 48.86 |
| 1024 | RRRR | 37.87 / 43.89 | 41.80 / 47.86 | 37.07 / 42.43 | **36.71 / 48.99** |
| 1024 | DRNR | **39.69 / 47.18** | 41.81 / 51.41 | 40.02 / 53.43 | 44.38 / 53.65 |
| 1024 | RNDR | 42.32 / 50.11 | 39.78 / 47.76 | 42.11 / 47.94 | **35.18 / 44.46** |

![相同八核下的推进中位数、独立测得的 Halo 交换与线程工作量差异](../evidence/mixed-hybrid/performance.png)

[汇总表](../evidence/mixed-hybrid/summary.csv) 中 `ratio_1x8` 和 `ratio_dddd` 分别先在每组内除以同布局 1×8 或相同配置 DDDD 的推进时间，再取 12 组中位数，小于 1 表示用时减少。配对比值和表中两个中位数的商通常不同。

- **大网格 DRNR** 的 1×8 中位数和 P90 都最小。4×2 的中位数只高 0.33 ms，但 12 组里仅 5 组快过 1×8，P90 高 6.26 ms。多开进程在这里没有给出可靠收益。
- **大网格 RNDR** 的 8×1 在 12 组里有 9 组快过 1×8，8 组是四种配置中最快。配对时间比为 0.887，耗时少 11.3%。1×8、2×4、4×2、8×1 都曾在至少一个区组中跑到第一。
- **大网格 NNNN** 的 4×2 相对 1×8 配对时间比也约 0.887，9 组更快。计入分发和回收后，两者中位数分别为 43.65 和 43.49 ms，优势消失。小网格 DRNR 的 8×1 单看推进最短，含分发和回收则从 2.36 增到 3.27 ms，超过 1×8 的 2.69 ms。
- `transfer_ms` 是每个 rank 从开始分发双层、同步、推进到汇集双层的完整计时，先跨进程取最大值再跨组取中位数。`jobs.csv` 的 `job_s` 包含一次启动、10 个用例、串行参照、预热、两次推进、校验和退出。四种配置按表头顺序的作业中位数为 2.73、2.64、2.82、3.45 s，不能把整个作业的时间当一次求解延迟。


### 通信时间为什么会随布局改变

固定进程数 $P$ 和网格 $N$，每步有 $P-1$ 个进程切口，各向对方发送一条完整旧层。96 步的有效发送量为 $2(P-1)(N+1)\times8\times96$ 字节，包含两端的左右壁，不计消息头、空邻居、集体校验与初末分发。$N=1024$ 的 2×4、4×2、8×1 各发 1.50、4.50、10.51 MiB。换墙面类型不改变这三个数字。

每次诊断先对每条线程分段累积 96 步，再做下面的跨线程汇总。表中为 $N=1024$、12 组中位数，前三列时间单位为 ms。

| 布局 | 组合 | 最长 Sendrecv | 非主线程等 Halo 均值 | 步末屏障均值 | 最慢线程计算高于均值 | 最慢进程平均计算高于均值 |
|---|---|---:|---:|---:|---:|---:|
| DRNR | 1×8 | 0.00 | 0.00 | 13.70 | 37.51% | 0.00% |
| DRNR | 2×4 | 12.49 | 9.84 | 9.07 | 35.22% | 4.83% |
| DRNR | 4×2 | 18.45 | 12.85 | 3.72 | 38.66% | 15.50% |
| DRNR | 8×1 | 21.60 | 0.00 | 0.00 | 23.84% | 23.84% |
| RNDR | 1×8 | 0.00 | 0.00 | 14.13 | 36.83% | 0.00% |
| RNDR | 2×4 | 12.40 | 9.20 | 8.29 | 29.14% | 6.65% |
| RNDR | 4×2 | 18.33 | 15.28 | 4.31 | 31.39% | 16.39% |
| RNDR | 8×1 | 17.87 | 0.00 | 0.00 | 25.31% | 25.31% |

1. `exchange_ms` 取各主线程两次 `MPI_Sendrecv` 累计时间的最大值，含邻居晚到、进程调度等等待。`halo_wait_ms` 只对非主线程平均，`step_wait_ms` 对全部线程平均。无对应操作时记零。DRNR 从 1×8 调到 4×2，步末等待从 13.70 降至 3.72 ms，同时产生 18.45 ms 的最长交换和 12.85 ms 的非主线程等待。这些区间跨线程重叠，无法相加得到总时间。
2. 对照全恒温 DDDD，同为大网格 4×2，DRNR 最长交换中位数从 16.25 增至 18.45 ms，最慢线程的计算超额由 28.59% 增至 38.66%。12 组中 9 组 DRNR 推进更慢，配对时间比 1.103。恒温节点只复制旧值，梯度和对流节点要计算法向项。左右壁开销分摊到各行，上下壁由首末线程集中承担，邻居可能因此晚到。
3. 旋转后重新对照。大网格 8×1 的 RNDR 相比 DRNR 有 8 组更快，配对时间比为 0.899。逐组相减后，最长交换的差值中位数为 −0.81 ms，线程计算超额差值却为 +3.88 个百分点。4×2 旋转后线程计算超额减少 4.84 个百分点，推进反而慢 6.25%。[旋转对照表](../evidence/mixed-hybrid/rotation.csv) 的差值均先配对再取中位数，末列单独统计 DRNR 比 DDDD 慢的次数。
4. `imbalance` 定义为最慢线程的累计行循环时间除以八线程均值，`rank_imbalance` 先算每进程的线程均值再取最大值与全局均值之比。八线程实际行数在小网格为 33 和七个 32，在大网格为 129 和七个 128。单看行数最多高于平均值 2.72% 和 0.68%，解释不了表中的差距。循环计时也包含线程被抢占的时间，不能把全部差距归给墙面计算。
5. 为检查慢线程是否集中在物理端，按每线程 `compute_s/rows` 做归一化，以下壁和上壁线程分别除以中间六条线程的均值。大网格 4×2 的 DRNR，上端线程每行耗时中位相对差为 +14.96%，两端之一最慢占 6/12 组。RNDR 对应 −12.88% 和 2/12 组。端部线程还处理大量内部行，CPU 与角色也固定，这些结果尚不足以分离单个边界节点的代价。
6. 诊断用独立运行的 `omp_get_wtime` 采样，常规路径编译掉逐步读钟。40 个组合的 `profile_ratio`（同组诊断耗时除以常规耗时的中位数）从 0.884 到 1.307。两次运行所处系统状态会变化，不能把诊断耗时直接当成常规运行的精确分解，更不能把 MPI 等待解释为链路传输时间。

**选择建议**　该机大网格 DRNR 优先从 1×8 开始，RNDR 先试 8×1，NNNN 若只计推进先试 4×2。短算例应优先按应用实际需要的分发和回收范围选型。暂不按边界名自动选配置。后续在[混合边界通信重叠](mixed-overlap.md)中固定 4×2 与 CPU 集，对照三种收发方式，补充两行分区与逐模式热量检查。未测跨节点通信和宿主硬件计数器。

### 复算与重新实测

[原始计时](../evidence/mixed-hybrid/records.csv) · [线程明细](../evidence/mixed-hybrid/workers.csv) · [作业记录](../evidence/mixed-hybrid/jobs.csv) · [验证日志](../evidence/mixed-hybrid/validation.log)

从根目录接续前面的 `b=build-par`。离线读表和[记录校验](../tests/mixed_hybrid_records.py)只用 Python 标准库，覆盖 12 类损坏记录。绘图需 Matplotlib 和中文字体（微软雅黑或 Noto Sans CJK）。在相同 Python、Matplotlib、字体环境里另可逐字节对比 PNG。跨机器应优先核对数字。

```bash
b=build-par
d=evidence/mixed-hybrid
python3 -B tests/mixed_hybrid_records.py -v
python3 -B scripts/mixed_hybrid_report.py "$d" "$b/replay"
cmp "$d/summary.csv" "$b/replay/summary.csv"
cmp "$d/rotation.csv" "$b/replay/rotation.csv"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_hybrid_plot.py \
  "$b/replay/summary.csv" "$b/replay/performance.png"
```

按行复算上述首末线程差异，依次输出每轴区间、布局、进程数、下端与上端每行计算时间偏差百分比、任一端最慢的组数。先用上面的脚本校验顺序和完整性。

```bash
python3 - <<'PY'
import csv
from statistics import mean, median
from pathlib import Path
from itertools import product
source=Path('evidence/mixed-hybrid')
data=list(csv.DictReader((source/'workers.csv').open()))
for n,layout,p in product(('256','1024'),('DDDD','DRNR','RNDR'),('1','2','4','8')):
    group=[r for r in data if (r['N'],r['layout'],r['ranks'])==(n,layout,p)]
    def run(offset):
        w=group[offset:offset+8]
        row=[float(r['compute_s'])/int(r['rows']) for r in w]
        mid=mean(row[1:-1])
        slow=max(range(8),key=row.__getitem__)
        return (row[0]/mid, row[-1]/mid,slow in (0,7))
    bottom,top,ends=zip(*(run(i) for i in range(0,96,8)))
    print(n,layout,p,*(round(100*(median(x)-1),2) for x in (bottom,top)),sum(ends))
PY
```

实测另需 8 个 MPI 槽与 8 个独立核心。先验证旋转关系，再在空闲机器启动实验。按 `lscpu -e=CPU,CORE` 调整编号，脚本会检查 CPU 集和同核线程。输出目录必须尚未创建。

```bash
b=build-par
python3 -B tests/mixed_rotation.py "$b"
out=$(mktemp -d "$b/experiment.XXXXXX")/mixed
python3 -B scripts/mixed_hybrid_run.py "$b" "$out" --cpus 0 2 4 6 8 10 12 14
python3 -B scripts/mixed_hybrid_report.py "$out" "$out"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_hybrid_plot.py \
  "$out/summary.csv" "$out/performance.png"
```

本机严格 Release 全套 127/127，纯串行 20/20。从 `30c6222` 导出源码重新构建混合边界相关目标，24 项 `mixed_` 测试通过。原 MPI 漏传侧壁负对照、常规和解析解 CLI、两个汇总 CSV、PNG 均复现。另在启用 SIMD 的 Release 和启用 ASan + UBSan 的 Debug 各跑 7 项 `mixed_hybrid_` 及 8×1 独立用例。消毒器关闭泄漏检查，未做 ThreadSanitizer 检测。原零温 SIMD 的开关不代表混合边界使用了专用 SIMD 内核。
