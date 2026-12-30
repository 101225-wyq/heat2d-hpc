# 混合边界下，哪些通信等待能被计算覆盖？

**H65～H66 · 2026-12-27 · 实现 485b21e**　沿用[固定八核的混合求解器](mixed-hybrid.md)，本轮固定 **4 个 MPI 进程，每进程 2 个 OpenMP 线程**。在这台机器上，每轴 1024 个区间时，三种布局的推进中位数、P90 和 MPI 调用耗时都下降。每轴 256 个区间时，两种混合布局的 P90 都上升。保留 `blocking` 为默认，在大网格上可用 `--exchange overlap` 显式开启重叠。

后续的[分段 MPI_Test 实验](mixed-progress.md)用同批重叠版作基线，分别统计检测自身开销与最终等待，并复测小网格长尾。

![不同网格和边界布局下，重叠及立即等待相对阻塞通信的变化](../evidence/mixed-overlap/performance.png)

## 三种路径如何分离影响

[CLI](../src/mixed_cli.cpp) 的选项放在 `uniform`、`limit` 或 `verify` 之前。C++ 调用在 [advance_mixed_hybrid](../include/heat2d/mixed_hybrid.hpp) 的最后一个参数选择 `MixedExchange`。不采样时，前一个参数传 `nullptr`。所有进程在投影前[集体核对](../src/mixed_mpi.cpp)模式和物理参数。`limit` 仅返回数值步长上限。

| 模式 | 每个时间步 | 对照用途 |
|---|---|---|
| `blocking` | 两次 `Sendrecv`，进程内屏障，按常规行序更新 | 保留上轮阻塞基线 |
| `split` | 两收两发，立即 `Waitall`，屏障，算独立行，再补依赖行 | 与重叠版使用相同请求和行序 |
| `overlap` | 两收两发，算独立行，`Waitall`，屏障，再补依赖行 | 把独立行更新放入通信窗口 |

三条路径均在步末同步后交换每线程私有指针。线程数为 1 时省去逐步线程屏障，进程数为 1 时直接走无邻居路径。`split` 对 `blocking` 同时改变消息调度和行序。要研究推迟等待本身，应在同一算例中比较 `overlap` 与 `split`。

### 怎样决定一行能否提前计算

五点差分读旧层的本行和相邻行。全局墙面条件由[共享行公式](../src/wall_sweep.hpp)处理，MPI 进程分区不引入新的物理边界。以每轴 1024 个区间为例，1025 条物理行按 257、256、256、256 分给四个进程。

| rank | 全局自有行（两端均含） | 可以先算 | 必须等 Halo |
|---:|---|---|---|
| 0 | 0～256 | 0～255 | 256 |
| 1 | 257～512 | 258～511 | 257、512 |
| 2 | 513～768 | 514～767 | 513、768 |
| 3 | 769～1024 | 770～1024 | 769 |

[联合内核](../src/mixed_hybrid.cpp) 在时间循环外把每个线程的区间 `[first,end)` 分成三段。中段 `[begin_work,end_work)` 可以只读旧层自有行，两侧各至多一行，其更新依赖外部数据。实际 1019 行可提前算，6 行要等。两点容易出错。

- 物理下壁和上壁的法向内邻行若在本进程，可直接更新。单行分区的唯一一行可能同时接触两个进程切口。通过 `begin_work < end` 的保护，只把它推迟一次。空线程没有行要写，仍参加屏障。
- [投递函数](../src/mpi_halo.hpp) 在进程主线程上先发两次 `MPI_Irecv`，再发两次 `MPI_Isend`。收缓冲是两条不同的 Halo，发送整行含两端壁温。同一行可作为两次发送的只读源。等四个请求全部完成后才能读接收区或复用发送区。

`MPI_THREAD_FUNNELED` 下仅初始化 MPI 的线程调用 MPI。其他线程可在主线程投递期间开始独立计算。等待后的屏障保护 Halo 可见性，步末屏障确保下一步发送的边缘行都已写完。诊断开关和三种模式采用 C++17 模板分派，常规路径没有逐步计时。使用非阻塞接口只能创建可重叠的窗口，实际通信进展还取决于 MPI 实现和邻居到达时刻。

## 验证结果

[联合测试](../tests/mixed_parallel.cpp) · [热量积分](../tests/mixed_heat.hpp) · [验证摘录](../evidence/mixed-overlap/validation.log)

- 1×8、2×4、3×2、4×2、4×1、8×1 共六种配置，各跑三种通信模式。按进程数 $P$ 取高度 $\max(5,2P+1)$、$\max(3,P)$、$\max(4,2P)$、$4P+3$。每档覆盖 81 种边型、0/1/2/17 步、跨切口热点和非零备用层。还验证恒温冲突、步长超限、进程模式或线程数不一致时两层不被改写。
- 每个配置、模式核对 $4\times81\times4+3\times201+9=1908$ 对场。合计 **34,344 对双层场**，相对串行最大绝对差 0，限值 $10^{-12}$。三种模式的解析解表均与[串行存档](../evidence/mixed/convergence.csv)一致，最大误差与加权 L₂ 的最后一档联合细化阶分别为 2.00012 和 2.00049。另用 [90° 旋转](../tests/mixed_rotation.py) 检查四种八核组合，最大差 $3.55\times10^{-15}$。
- 全域按旧层向外功率 $P^n$ 独立核对 $E^{n+1}-E^n+\Delta t P^n$。恒温端反力包含相邻自然边界的半段通量补偿。三组非稳态例各 200 步，共 **10,800 步**，最大单步残差 $5.14\times10^{-15}$，最大累计残差 $2.39\times10^{-14}$，分别低于 $10^{-12}$ 和 $10^{-11}$。
- 另在三档高度连续推 1、6、17 步，每次调用末步按线程拥有行重建储热变化，加入穿过上下切口的有向导热功率。909 次非空子域核验的最大残差为 $3.09\times10^{-15}$，低于 $10^{-12}$。这样可以查出全域相加时相互抵消的局部错误。详见[子域积分推导](mixed-hybrid.md#为什么再核对每个线程的热量)。

## 八核实测

[环境](../evidence/mixed-overlap/environment.txt) · [作业](../evidence/mixed-overlap/jobs.csv) · [逐次计时](../evidence/mixed-overlap/records.csv) · [逐线程明细](../evidence/mixed-overlap/workers.csv) · [汇总表](../evidence/mixed-overlap/summary.csv) · [六批复核](../evidence/mixed-overlap/batches.csv)

- Ryzen 9 8945HX，WSL2 Ubuntu 24.04，G++ 13.3，Open MPI 4.1.6，Release `-O3 -DNDEBUG -ffp-contract=off`，项目 SIMD 开关关闭。固定 WSL 拓扑中八个不同核心的 CPU 0、2、4、6、8、10、12、14，按 rank 和线程编号绑核并校验。`OMP_DYNAMIC=FALSE`，`OMP_WAIT_POLICY=ACTIVE`。
- [边界顺序](../tools/mixed_cases.hpp) 为左、右、下、上。DDDD 均为恒温 20。DRNR 为左壁恒温 20，右壁对流系数 2、环境温度 0，下壁向外梯度 4，上壁对流系数 2、环境温度 10。RNDR 把这套条件逆时针旋转 90°。单位正方形、$\alpha=k=1$、$T_0=20+40\sin(\pi x)\sin(\pi y)$，每轴 $N$ 个区间、$N+1$ 个节点，$\Delta t=1/(8N^2)$，各推 96 步。跨网格比较计算规模，物理终止时间不同。
- [调度脚本](../scripts/mixed_overlap_run.py) 每个区组新启动一个 MPI 作业，在同一作业里依次跑 6 个算例，每例紧邻运行三种模式。6 批各 6 个区组，每例在每批都经历三模式的全部 6 种排列。每种排列在 6 个算例位置各出现一次，常规、诊断各先行 3 次。每次启动前观察 0.4 s，要求平均忙占比 ≤5%、单核峰值 ≤25%。36 次均首次通过，最高分别为 0.91%、4.76%。没有删除慢轮。
- [采集程序](../tools/mixed_hybrid_bench.cpp) 每例每模式预热 8 步，常规、诊断均从相同初值重启。648 次常规和 648 次诊断均与串行第 96、95 步逐点比较，两层最大绝对差 0。性能测试只在结束时回收两层，热量逐步核算在独立的正确性测试中完成。
- 每次先取各 rank 本地时长的最大值，再对 36 次求中位数和 P90。P90 用线性插值，在这一样本量下是第 32、33 个顺序统计量的平均。推进时间含参数核对、线程组、恒温投影、通信和推进，排除 MPI 启动、初值分发、回收、串行参考和比较。`total_ms` 从双层分发前计到双层回收后，仍不含启动。

### 主结果

下表均为 ms。前三个模式列为**未插桩的推进中位数 / P90**。MPI 列为独立诊断的累计 MPI 调用耗时中位数。配对胜次统计同区组内重叠用时更短的次数。

| N | 布局 | blocking | split | overlap | MPI 阻塞 → 重叠 | 重叠胜阻塞 | 重叠胜 split |
|---:|---|---:|---:|---:|---:|---:|---:|
| 256 | DDDD | 2.001 / 2.843 | 2.070 / 2.828 | 2.044 / 2.753 | 0.964 → 0.967 | 20/36 | 17/36 |
| 256 | DRNR | 2.007 / 2.714 | 1.777 / 2.908 | 1.988 / 2.859 | 0.962 → 0.751 | 16/36 | 20/36 |
| 256 | RNDR | 2.038 / 3.278 | 2.298 / 3.433 | 1.926 / 3.696 | 1.134 → 0.954 | 18/36 | 21/36 |
| 1024 | DDDD | 24.911 / 37.712 | 24.682 / 36.134 | 23.639 / 32.113 | 7.810 → 7.488 | 29/36 | 26/36 |
| 1024 | DRNR | 25.816 / 36.667 | 24.829 / 34.138 | 24.608 / 35.893 | 8.600 → 8.578 | 25/36 | 19/36 |
| 1024 | RNDR | 27.334 / 39.807 | 25.908 / 39.914 | 23.748 / 36.507 | 10.613 → 8.401 | 24/36 | 23/36 |

图中相对变化按各自统计量之比减一。`ratio` 和 `ratio_split` 则先在每个区组把该模式用时除以同例阻塞版或立即等待版用时，再取中位数。两种算法可能给出不同方向。`batches.csv` 用连续六组作为一批，每批只有 6 个样本，批内 P90 仅用于检查方向。

- **1024 RNDR**。重叠对阻塞的推进中位数、P90、MPI 用时分别降低 **13.12%、8.29%、20.84%**。36 组中 24 组推进更快，配对时间比为 0.918。6 批里有 5 批三项同时降低。计入分发、回收后中位数仍由 33.94 降到 29.90 ms。相对 `split`，推进中位数、P90 分别降低 8.34%、8.54%，推迟等待在此布局上有可见收益。
- **1024 DRNR**。对阻塞的三项降幅为 4.68%、2.11%、0.25%，其中 MPI 只相差约 0.021 ms。6 批里有 3 批三项同时降低。对 `split` 的中位数仅低 0.89%，P90 却高 5.14%。在重视长尾的场景应把 `split` 也纳入复测。
- **1024 DDDD**。三项分别降低 5.11%、14.85%、4.12%。重叠在 29/36 组推进更快，但三项同时降低只有 2/6 批。不能把三项的汇总改善当作每批均能复现的保证。
- **256 DRNR 和 RNDR**。MPI 用时分别降 21.98% 和 15.93%，但推进 P90 升 5.34% 和 12.76%。重叠相对阻塞分别只赢 16/36 和 18/36 组。短算例没有稳定的端到端收益证据。对 256 DDDD，推进中位数也增加了 2.15%。

### 等待移到了哪里

时间单位为 ms，每个线程在诊断运行中累计 96 步。`post_ms` 为主线程发起四个请求的最长累计时间，`wait_ms` 在非阻塞模式为最长 `Waitall`，阻塞模式含两次 `Sendrecv` 的全部耗时。`mpi_ms` 先在每个 rank 把投递和等待相加，再跨 rank 取最大值。各列分别取 36 组中位数，各自的最大值可能来自不同进程，**不能把表中投递与等待列直接相加**。

| N | 布局 | 模式 | 投递 | 等待或 Sendrecv | MPI 合计 | 非主线程等 Halo 均值 | 步末屏障均值 |
|---:|---|---|---:|---:|---:|---:|---:|
| 256 | DRNR | blocking | 0.000 | 0.962 | 0.962 | 0.855 | 0.188 |
| 256 | DRNR | split | 0.133 | 0.812 | 0.915 | 0.848 | 0.191 |
| 256 | DRNR | overlap | 0.160 | 0.650 | 0.751 | 0.730 | 0.107 |
| 256 | RNDR | blocking | 0.000 | 1.134 | 1.134 | 0.983 | 0.223 |
| 256 | RNDR | split | 0.135 | 0.982 | 1.072 | 0.848 | 0.190 |
| 256 | RNDR | overlap | 0.158 | 0.848 | 0.954 | 0.846 | 0.107 |
| 1024 | DRNR | blocking | 0.000 | 8.600 | 8.600 | 7.171 | 1.208 |
| 1024 | DRNR | split | 0.220 | 8.538 | 8.726 | 7.216 | 1.302 |
| 1024 | DRNR | overlap | 0.676 | 8.038 | 8.578 | 8.173 | 0.215 |
| 1024 | RNDR | blocking | 0.000 | 10.613 | 10.613 | 9.128 | 1.371 |
| 1024 | RNDR | split | 0.216 | 9.674 | 9.881 | 7.907 | 1.383 |
| 1024 | RNDR | overlap | 0.668 | 8.136 | 8.401 | 8.176 | 0.206 |

- RNDR 大网格从 `split` 到 `overlap`，最长 `Waitall` 从 9.67 降至 8.14 ms。DRNR 从 8.54 降至 8.04 ms，但投递耗时从 0.22 增至 0.68 ms。只盯 `Waitall` 容易高估最终收益。
- 大网格 DRNR 从阻塞到重叠，全部线程步末等待均值从 1.21 降至 0.21 ms，非主线程在 Halo 屏障的等待均值却由 7.17 增至 8.17 ms。重叠时这个屏障还受主线程本地计算和到达时刻影响。这些区间在不同线程上并发发生，且来自另一次运行，不能相加或从常规耗时中直接扣除。
- 三种模式每步逻辑消息量相同，4 个进程共 3 个切口，双向各传整行。96 步有效发送量为 $6(N+1)\times8\times96$ 字节。小网格每步有 251 条独立行，大网格有 1019 条，能够覆盖通信的计算窗口差别很大。小网格耗时只有几毫秒，额外调用、拆分循环、线程到达波动都可能抵消收益。这里没有直接测量链路延迟、后台 MPI 进展或抢占，不能锁定单一原因。
- 本轮全部相对值均来自同批对照。机器状态会变化，不将上一轮八核数据拼作本轮基线。仍需跨节点和不同 MPI 实现验证。下一轮优先固定 4×2 与 1024 区间，研究由主线程在独立行完成前适当推进 MPI 请求能否降低 DRNR 长尾，同时监控投递和线程等待开销。


## 复现

Ubuntu 24.04，C++17、CMake ≥3.22、Ninja、Open MPI、OpenMP、Python ≥3.10。以下命令在项目根目录的 Bash 里运行，混合边界 CTest 和 CLI 需至少四个 MPI 槽。第一例故意让每个进程只有一行，用两个线程验证空线程和双侧接收。`cmp` 应全部通过。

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
for mode in blocking split overlap; do
  mpirun --bind-to none -n 3 "$b/heat2d_mixed_hybrid" --exchange "$mode" \
    "${args[@]}" > "$b/$mode.csv"
  cmp "$b/serial.csv" "$b/$mode.csv"
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" \
    verify > "$b/eigen-$mode.csv"
  cmp evidence/mixed/convergence.csv "$b/eigen-$mode.csv"
  echo "Matched $mode CLI and eigen"
done
```

额外的八进程和旋转测试需要八个 MPI 槽。六配置总数由 CTest 里的五种配置与这里的 8×1 相加，重复执行只计一次。

```bash
OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE mpirun --bind-to none -n 8 "$b/mixed_hybrid_tests"
for mode in blocking split overlap; do
  python3 -B tests/mixed_rotation.py "$b" --exchange "$mode" > "$b/rot-$mode.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$b/rot-$mode.csv"
done
```

[离线汇总](../scripts/mixed_overlap_report.py)和[回归](../tests/mixed_overlap_records.py)仅依赖 Python 标准库。回归检查六种排列的覆盖、分位数和 12 类损坏数据。画图另需 Matplotlib 和微软雅黑或 Noto Sans CJK，可按本机 Python 环境替换解释器路径。

```bash
python3 -B tests/mixed_overlap_records.py -v
d=evidence/mixed-overlap
python3 -B scripts/mixed_overlap_report.py "$d" "$b/replay"
cmp "$d/summary.csv" "$b/replay/summary.csv"
cmp "$d/batches.csv" "$b/replay/batches.csv"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_overlap_plot.py \
  "$b/replay/summary.csv" "$b/replay/performance.png"
```

重新测量时用 `lscpu -e=CPU,CORE` 选择八个不同核心，先停止其他计算任务。采集脚本要求新目录，避免覆盖存档。

```bash
out=$(mktemp -d "$b/experiment.XXXXXX")/mixed-overlap
python3 -B scripts/mixed_overlap_run.py "$b" "$out" --cpus 0 2 4 6 8 10 12 14
python3 -B scripts/mixed_overlap_report.py "$out" "$out"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_overlap_plot.py \
  "$out/summary.csv" "$out/performance.png"
```

[验证日志](../evidence/mixed-overlap/validation.log)保留了本机严格 Release、单独开启 MPI 或 OpenMP、启用 SIMD 和 ASan + UBSan 的检查摘要。消毒器关闭了泄漏检测，没有运行 ThreadSanitizer。启用 SIMD 时另验原有零温 MPI 的重叠与双层测试，因为两个入口现在共享投递函数。混合边界仍使用通用行内核。干净快照重建后，三种模式的样例、收敛表、原 MPI 漏传侧壁的负对照、两张统计表和图都与存档相符。

## 源码对照

可阅读并行线性求解库 [hypre v2.32.0](https://github.com/hypre-space/hypre/tree/v2.32.0) 中的[结构网格独立区划分](https://github.com/hypre-space/hypre/blob/v2.32.0/src/struct_mv/computation.c#L94-L100)、[非阻塞收发](https://github.com/hypre-space/hypre/blob/v2.32.0/src/struct_mv/struct_communication.c#L1035-L1064)和[分两轮矩阵向量乘](https://github.com/hypre-space/hypre/blob/v2.32.0/src/struct_mv/struct_matvec.c#L174-L269)。源码阅读时重点看 `HYPRE_OVERLAP_COMM_COMP` 对独立区的影响，后续可用 ex3 比较开关前后残差与等待时间。上游采用 Apache-2.0 或 MIT，本轮只做源码对照，未复制或运行上游代码。
