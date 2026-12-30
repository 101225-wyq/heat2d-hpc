# 限制轮询、只检查接收、批量检测，哪一种更省时？

**H69～H70 · 2026-12-27 · 实现 fe0af94**　固定 4 个 MPI 进程，每进程 2 个 OpenMP 线程，96 步。主对照是本轮修正后的逐请求 `poll`。另在同一个作业重测 `overlap` 和 `blocking`，分别回答是否值得轮询、是否值得替换默认实现。

**建议优先试用 `recv`，保持默认 `blocking`。** 相对修正后的 `poll`，两轮大网格的两种布局里，`recv` 的 MPI 用时均降低 24.60%～28.79%，推进中位数均降低 8.32%～17.57%。在 256 区间的 RNDR 上，三组实验的 P90 都降低。相同网格下 DRNR 的长尾仍可能恶化。`limited` 和 `some` 均减少了调用，但未在各组稳定缩短耗时。结论限于这台机器、这个 MPI 实现和 4×2 配置。

后续的[小网格 DRNR 慢轮复测](mixed-tail.md)将收发等待分开计时，并验证主线程独自处理切口行后能否降低同步开销。

## 两轮交错测试

下图是相对同轮逐请求 `poll` 的百分比变化。每个格子独立计算，负值表示时间缩短。两轮使用不同顺序，分别启动 36 个 MPI 作业。每个作业先后跑两个网格和两种布局，每例都跑六种模式。

![六种模式中三种新策略相对修正基线的变化](../evidence/mixed-light/comparison.png)

**只检测接收请求的收益集中在大网格。** 下表逐项列出 `poll → recv` 的毫秒数。MPI 用时取自独立诊断，包含投递、检测与最终等待。胜次是 36 个区组里 `recv` 推进更快的次数。

| 每轴区间 | 边界 | 轮次 | 推进中位数 | 推进 P90 | MPI 用时中位数 | 胜次 |
|---:|---|---|---:|---:|---:|---:|
| 256 | DRNR | 首轮 | 2.456 → 2.290 | 3.381 → 3.246 | 1.397 → 1.089 | 21/36 |
| 256 | DRNR | 复测 | 2.135 → 2.269 | 3.230 → 3.347 | 0.822 → 1.040 | 16/36 |
| 256 | RNDR | 首轮 | 2.292 → 2.267 | 3.217 → 3.095 | 1.254 → 1.069 | 20/36 |
| 256 | RNDR | 复测 | 2.095 → 2.039 | 3.253 → 3.066 | 1.079 → 0.825 | 19/36 |
| 1024 | DRNR | 首轮 | 29.089 → 23.978 | 37.818 → 32.906 | 11.107 → 8.033 | 20/36 |
| 1024 | DRNR | 复测 | 28.822 → 24.775 | 36.701 → 37.914 | 10.406 → 7.410 | 20/36 |
| 1024 | RNDR | 首轮 | 31.194 → 27.748 | 38.827 → 37.118 | 12.812 → 9.660 | 22/36 |
| 1024 | RNDR | 复测 | 27.445 → 25.162 | 38.002 → 36.405 | 10.817 → 8.113 | 16/36 |

- **1024 DRNR**　只查接收时，两轮的 MPI 用时下降 27.68% 和 28.79%，中位耗时下降 17.57% 和 14.04%。P90 首轮下降 12.99%，复测升高 3.31%。与完全不轮询的 `overlap` 相比，MPI 用时下降 24.33% 和 21.21%，推进中位数下降 17.29% 和 3.79%。复测中 `poll` 的中位数甚至比 `blocking` 慢，基线选择影响改善幅度。
- **1024 RNDR**　只查接收的中位耗时下降 11.05% 和 8.32%，P90 下降 4.40% 和 4.20%，MPI 用时下降 24.60% 和 25.00%。换成 `overlap` 基线，中位耗时分别变化 +2.42% 和 −12.06%。因此即使相对 `poll` 连续改善，也要和不轮询版本直接比较。
- **256 RNDR**　`recv` 的 P90 下降 3.81% 和 5.74%，MPI 用时下降 14.73% 和 23.57%。**256 DRNR** 则出现相反方向，P90 变化 −3.97% 和 +3.63%，MPI 用时变化 −22.02% 和 +26.49%。首轮 256 区间任一布局的 P90 逐批剔除范围都跨过 0，因而追加小网格专场，核查长尾收益能否重现。

### 为什么调用次数少了，推进时间仍可能上升

以第二轮的 1024 DRNR 为例。下表列出 96 步中四个进程的调用总数中位数、各项时间中位数（ms）及在最终等待前已检测为完成的请求比例。`recv` 的分母只含接收请求。各耗时统计量来自不同测量、不同进程，不能直接相加。

| 方式 | 调用数 | 轮数 | 检测完成比例 | 检测 | 最终等待 | MPI 合计 | 推进中位数 | 推进 P90 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| poll | 58,536.5 | 28,126 | 79.30% | 2.115 | 8.034 | 10.406 | 28.822 | 36.701 |
| limited | 1,152 | 384 | 26.39% | 0.168 | 8.890 | 9.197 | 29.203 | 35.742 |
| recv | 28,099 | 26,719 | 83.25% | 1.765 | 5.216 | 7.410 | 24.775 | 37.914 |
| some | 28,414.5 | 28,414.5 | 79.86% | 2.053 | 8.396 | 10.498 | 26.620 | 36.870 |

1. `limited` 对应的检测时间大幅减少，但最终等待从 8.034 升到 8.890 ms，推进中位数增加 1.32%。主线程很早检查一次，余下的独立行计算期间没有更多检查点。
2. `recv` 将调用数减少约一半，同时缩短最终等待和非主线程 Halo 屏障等待。后者从 9.606 降到 6.793 ms。在这个算例上，少检查发送请求仍能让接收与计算有效交错。
3. `some` 的调用数也约减半，检测时间却只从 2.115 降至 2.053 ms。批量接口一次扫描多个槽，调用次数和工作量不成比例。在 1024 RNDR 上，两轮 `some` 的 MPI 用时都下降，P90 却分别升高 4.16% 和 6.53%。单凭调用次数、完成比例或最终等待都不能为默认策略做决定。

[首轮分批敏感性](../evidence/mixed-light/first/compare.csv)和[复测分批敏感性](../evidence/mixed-light/repeat/compare.csv)也给出配对统计。以 1024 RNDR 的第二轮为例，接收轮询的推进中位数下降 8.32%，`recv` 仅在 16/36 对作业内跑得更快，逐对作比后的中位变化为 +1.37%。两组分布的中位数不能预测某次配对必然提速。

## 只跑小网格，P90 会怎样？

另开 72 个 MPI 作业，只跑每轴 256 区间。下表时间单位为 ms。后三列都以本组 `poll` 为基线，MPI 用时是诊断的中位数。原始数据可从[常规和诊断记录](../evidence/mixed-light/small/records.csv)与[逐线程明细](../evidence/mixed-light/small/workers.csv)复算。

| 布局 | 模式 | 中位数 | P90 | MPI 用时 | 中位数变化 | P90 变化 | MPI 用时变化 |
|---|---|---:|---:|---:|---:|---:|---:|
| DRNR | blocking | 1.839 | 3.207 | 1.015 | -10.79% | +16.93% | +11.30% |
| DRNR | overlap | 2.064 | 2.846 | 0.782 | +0.12% | +3.78% | -14.26% |
| DRNR | poll | 2.061 | 2.743 | 0.912 | 基线 | 基线 | 基线 |
| DRNR | limited | 2.216 | 2.896 | 0.671 | +7.52% | +5.58% | -26.36% |
| DRNR | recv | 2.021 | 2.885 | 0.702 | -1.93% | +5.20% | -23.02% |
| DRNR | some | 2.142 | 2.905 | 0.970 | +3.94% | +5.93% | +6.38% |
| RNDR | blocking | 1.967 | 2.874 | 0.817 | -6.32% | -8.05% | -3.07% |
| RNDR | overlap | 1.895 | 3.049 | 0.727 | -9.76% | -2.44% | -13.75% |
| RNDR | poll | 2.100 | 3.125 | 0.843 | 基线 | 基线 | 基线 |
| RNDR | limited | 2.002 | 2.959 | 0.725 | -4.65% | -5.33% | -14.02% |
| RNDR | recv | 2.030 | 2.872 | 0.848 | -3.34% | -8.10% | +0.59% |
| RNDR | some | 1.843 | 3.079 | 0.889 | -12.26% | -1.48% | +5.37% |

- **DRNR**　`recv` 的 MPI 用时下降 23.02%，P90 从 2.743 升至 2.885 ms。三种新策略的 P90 都高于 `poll`，这个组里应优先保留逐请求检查。若目标是推进中位数，`blocking` 最短。
- **RNDR**　`recv` 的 P90 从 3.125 降至 2.872 ms，MPI 用时升高 0.59%。与 `blocking` 的 2.874 ms 只差约 0.002 ms，无法由此认定 `recv` 明显优于默认模式。`some` 的推进中位数最短，但 P90 高于 `recv`。
- **对批次的敏感性**　每次去掉一批 6 个作业，[剩余 66 个样本](../evidence/mixed-light/small/compare.csv)中，`recv` 相对 `poll` 的 P90 变化在 DRNR 为 +3.87%～+9.04%，在 RNDR 为 −10.85%～−0.96%。两组内方向各自保持。若目标是两个布局均降低 P90，现有数据不足以启用统一的自动切换。

## 为什么要重测基线

[收发投递](../src/mpi_halo.hpp)按接收下邻、接收上邻、发送上邻、发送下邻排列。上轮 `cc4eae7` 的活动掩码把后两个槽位的邻居写反。首、末进程会轮询一个面向 `MPI_PROC_NULL` 的发送请求，漏查一个真实发送。最后的 `MPI_Waitall` 仍等待全部四个槽，旧的双层温度和热量核验仍有效。旧计时刻画的是有缺陷的实现，旧的请求完成比例不能解释成真实邻居的完成比例。原始记录保留，全部新比较使用相同构建重测的基线。

[测试程序](../tests/mixed_parallel.cpp)用 MPI 的 PMPI profiling 接口记录实际投递的槽地址、方向和目标。逐个检测时核对槽位是否合法，批量检测时核对批长度，分别核对观测到的调用数和完成数。计时二进制不链接测试探针。将活动掩码在构建目录的临时副本改回旧顺序后，4×2 的 `probe.valid` 断言按预期失败。原先只核对总次数的断言无法区分一真一假的请求被互换。

## 三种通信进展策略

[接口与计数器](../include/heat2d/mixed_hybrid.hpp) · [核心循环 poll_work](../src/mixed_hybrid.cpp) · [参数解析](../src/mixed_cli.cpp)

| 模式 | 主线程做什么 | 可能付出的代价 |
|---|---|---|
| `poll` | 每 K 条独立行，用 `MPI_Test` 逐一检查尚未完成的真实邻居收发 | 一个检查点可进入 MPI 四次 |
| `limited` | 仅在每步第一个可用检查点逐个检查一次，之后连续计算 | 邻居稍晚投递时可能错过推进机会 |
| `recv` | 每 K 行仅检查接收，两个接收都完成或没有活动接收时停止 | 发送请求仍要在最后完成 |
| `some` | 同一检查点改为一次 `MPI_Testsome` 批量检查真实收发 | 批量接口扫描请求数组，内部进展次数也可能改变 |

K 对所有四种轮询方式相同，256 区间取 16，1024 区间取 1。沿用旧实验的间隔，未按新数据重新选参。最后一段后直接进入 `MPI_Waitall`。只允许初始化 MPI 的线程调用 MPI，其他线程计算自己的独立行。完成等待并通过 Halo 屏障后才读取接收区，步末再次同步后换层。五点差分、角点处理、负载划分、消息数和字节数保持不变。

- `limited` 限制的是每进程每步的**检查轮数**。在本次两种网格中四个主线程每步都有检查点，每步共检测 2+4+4+2 个真实收发请求，96 步恰好调用 1152 次。小网格四个主线程各有 33、31、31、31 条独立行。K=16 时只有首进程可能执行第二轮，其余三个本来就至多一轮。因此小网格上限频能节省的检查本就有限。
- `recv` 的可检测请求总数为 576。每一步仍双向发送完整的边缘行。收到需要的数据不保证本地发送缓冲已可覆盖，必须完成发送才允许下一步复用。
- `some` 的首进程将请求槽 1、3 互换，取前两个，末进程取中间两个，内部分区取四个。直接操作原数组，避免用已完成请求的副本再次等待。传给批量接口的长度不变，已经完成的非持久请求自动变为空句柄。每轮只加一次调用计数，实际完成数可大于调用数。返回 0 表示本次未报告完成，下次可继续。`MPI_UNDEFINED` 表示没有活动请求。参见 [MPI 4.1 多请求完成语义](https://www.mpi-forum.org/docs/mpi-4.1/mpi41-report/node76.htm)。
- 本机 Open MPI 4.1.6 的 `OPAL_ENABLE_PROGRESS_THREADS=0`。[默认 MPI_Test 路径](https://github.com/open-mpi/ompi/blob/v4.1.6/ompi/request/req_test.c#L31-L95)首次未完成可推进一次并复查。[MPI_Testsome 默认路径](https://github.com/open-mpi/ompi/blob/v4.1.6/ompi/request/req_test.c#L265-L340)先扫描数组，若有活动请求但没有完成项，调用一次 `opal_progress()` 后返回本次扫描的 0，下一次检查才可能观察到完成。若已发现完成项，走完成处理分支。这是特定实现与版本的行为。实验没有直接计数内部回调，不能据此断定数据到达时刻。源码仅供阅读，未复制或重编上游代码。

## 性能实验怎么读

[作业顺序](../scripts/mixed_light_run.py) · [计时程序](../tools/mixed_hybrid_bench.cpp) · [离线统计](../scripts/mixed_light_report.py) · [顺序与预算回归](../tests/mixed_light_records.py)

- [本机配置](../evidence/mixed-light/first/environment.txt)为 Ryzen 9 8945HX，WSL2 Ubuntu 24.04，G++ 13.3，Open MPI 4.1.6。C++17 Release，`-O3 -DNDEBUG -ffp-contract=off`，关闭项目 SIMD。固定 4×2，分别绑定 WSL 报告的八个不同核心对应的 CPU 0、2、4、6、8、10、12、14。`OMP_DYNAMIC=FALSE`、`OMP_WAIT_POLICY=ACTIVE`。每个作业启动前观察 0.4 秒，平均忙占比 ≤5%、单核峰值 ≤25% 才运行，最多试 30 次。本轮所有作业第一次检查即满足门槛。此门槛不能排除运行中的抢占或宿主机干扰。
- [物理问题](../tools/mixed_cases.hpp)沿用单位方板，$\alpha=k=1$，初温 $20+40\sin(\pi x)\sin(\pi y)$，$\Delta t=1/(8N^2)$，每轴 N 个区间、N+1 个节点。壁面按左、右、下、上排列。DRNR 是左壁恒温 20，右壁对流系数 2、环境 0，下壁外法向温度梯度 4，上壁对流系数 2、环境 10。RNDR 将边界与参数整体逆时针旋转 90°。每个网格内比较相同步数与终止时间。
- [首轮](../evidence/mixed-light/first/summary.csv)与[复测](../evidence/mixed-light/repeat/summary.csv)各有 36 个新启动的 MPI 作业。每作业 4 个算例、每例 6 个模式，算例及模式位置按平衡序列轮换，复测改变两级次序和诊断先后。每个算例在四个位置各出现 9 次。每种模式在每个位置出现 6 次，其中 3 次先跑常规，3 次先跑诊断。每个有向相邻模式对出现 6 次。所有原始样本保留。
- 看到首轮小网格 P90 对批次敏感后，追加[小网格专场](../evidence/mixed-light/small/summary.csv)。只跑 256 区间、两种边界、同样六个模式，独立启动 72 个作业。每种模式顺序与算例位置、常规或诊断先后的每个组合都出现 3 次。每个区组不再混入 1024 区间计算。测试时段与作业长度均变化，单列结果，不与前两轮合并，也不把变化仅归因于缓存。
- 每种模式预热 8 步，从同一初值分别连续推进 96 步做常规和诊断。常规版关闭逐步读钟，推进耗时取各进程最大值，含参数核对、投影、建队、通信、计算和同步。`total_ms` 另含分发、回收等开销。都不含启动、预热、串行参照和结果核对。共 144 个独立作业，2592 次常规和 2592 次诊断均回收第 95、96 步与串行比对，两层最大差 0。
- 诊断中每个主线程在 96 步内分别累计投递、检查、最终等待，合计取跨进程最大值，再跨作业取中位数，记作 MPI 用时。它是主线程花在通信相关代码内的墙钟时间，包含检查循环，未直接测量链路时延或物理传输时长。`test_ms`、`wait_ms` 等分项取各自最大值，不能直接相加。批量模式首次整理槽位的少量操作计入推进时间，在检查计时区间之外。常规和诊断各自运行，不能直接相减。
- P90 按升序数组的零基位置 $0.9(n-1)$ 做线性插值。36 次对应第 32、33 个值的均值，72 次对应第 64、65 个值按 0.1、0.9 加权。相对变化为候选统计量除以同批基线统计量再减一。`compare.csv` 另给出同作业配对胜次、配对比值中位数、每六作业分批及逐批剔除的变化范围。P90 行的配对列描述单次推进快慢，不是单次样本的 P90。剔除范围用于检查单批影响，不能作为置信区间。

## 数值与工程验收

[验证日志](../evidence/mixed-light/validation.log) · [16 组逐步热量核验汇总](../evidence/mixed-light/heat.csv)

1. 计时前对四种轮询方式分别执行解析解与旋转检查。末档最大误差和加权 L₂ 的联合细化阶分别为 2.00012 和 2.00049，表格与[串行基准](../evidence/mixed/convergence.csv)逐字节匹配。1×8、2×4、4×2、8×1 的旋转误差最大 $3.55\times10^{-15}$。
2. 主矩阵覆盖阻塞、投递后立即等待、非阻塞重叠及四种轮询，组合 1×8、2×4、3×2、4×2、4×1、8×1。每组 81 种边型及各档行高、步数，含单行分区、无任务线程、左右侧壁、奇偶步、参数冲突与无效间隔。共 $7\times6\times1908+4\times6\times16=80520$ 对双层场，最大差 0。25,200 个热量步单步最大残差 $5.14\times10^{-15}$，累计最大 $2.39\times10^{-14}$，2121 个非空子域最大残差 $3.09\times10^{-15}$。
3. [独立热量核验](../tests/mixed_progress_heat.cpp)在与计时相同的 4 组网格与边界上逐步回收两层。检查主线程实际执行检测、其他线程不检测、各模式的调用和完成数符合预算。用[旧层边界净外流功率](../tests/mixed_heat.hpp)检验 $E^{m+1}-E^m+\Delta t P^m_{out}$ 以及从初值至当前的累计收支，包含恒温端反力、给定梯度、对流和角点权重。四种方式共 1536 步，双层最大差 0，单步和累计残差最大分别为 $3.83\times10^{-15}$ 和 $3.55\times10^{-15}$。要求双层差 ≤$10^{-12}$，单步、子域残差 <$10^{-12}$，累计残差 <$10^{-11}$。
4. 严格 Release 全套 140 项通过，纯串行 20 项，单独启用 MPI、OpenMP 的混合边界各 11 项。启用 SIMD 的 Release 与 ASan + UBSan 的 Debug 各通过 20 项相关测试，另测 8×1。消毒器关闭泄漏检测，未运行 ThreadSanitizer。用 fe0af94 的干净源码快照重建，37 项混合边界测试通过。四种方式的示例、解析解和 96 步热量表与存档逐字节匹配。离线复算的 9 份统计表和对照图逐字节一致。

## 从源码复现

使用 Ubuntu 24.04、C++17、CMake ≥3.22、Ninja、Open MPI、OpenMP 和 Python ≥3.10。在仓库根目录按顺序执行下面的 Bash 命令。CTest 需要至少四个进程槽。主机和数学库变化时先核对误差阈值，逐字节比较只在本机相同环境验收。

```bash
set -e
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 4
ctest --test-dir "$b" -R '^mixed_' --no-tests=error --output-on-failure -j 12
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
args=(uniform 33 17 0.0001 25 D:20 R:2:0 N:4 R:2:10)
"$b/heat2d_mixed" "${args[@]}" > "$b/serial.csv"
for mode in poll limited recv some; do
  run=(mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" --poll-rows)
  "${run[@]}" 1 verify > "$b/eigen-$mode.csv"
  cmp evidence/mixed/convergence.csv "$b/eigen-$mode.csv"
  for k in 1 16; do
    "${run[@]}" "$k" "${args[@]}" > "$b/$mode-$k.csv"
    cmp "$b/serial.csv" "$b/$mode-$k.csv"
  done
  mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$mode" > "$b/heat-$mode.csv"
  cmp evidence/mixed-progress/heat.csv "$b/heat-$mode.csv"
  echo "Matched $mode eigen, two CLI intervals and full heat audit"
done
```

上述 `cmp` 对比 H67 已有串行基准及热量表。另有八进程检查和旋转对照，需要八个进程槽。

```bash
OMP_NUM_THREADS=1 mpirun --bind-to none -n 8 "$b/mixed_hybrid_tests"
for mode in poll limited recv some; do
  python3 -B tests/mixed_rotation.py "$b" --exchange "$mode" --poll-rows 1 > "$b/rot-$mode.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$b/rot-$mode.csv"
done
```

复现发送槽的负对照时，在上述 Ninja 静态库构建下使用临时目录，仓库源码保持不变。程序应以非零状态退出并输出 `probe.valid` 断言失败，表示独立探针能发现旧缺陷。

```bash
h=$(mktemp -d "$b/probe.XXXXXX")
sed 's/{down,up,up,down}/{down,up,down,up}/' src/mixed_hybrid.cpp > "$h/wrong.cpp"
if cmp -s src/mixed_hybrid.cpp "$h/wrong.cpp"; then exit 1; fi
mpic++ -std=c++17 -ffp-contract=off -O3 -DNDEBUG -fopenmp -Iinclude -Isrc \
  "$b/CMakeFiles/mixed_hybrid_tests.dir/tests/mixed_parallel.cpp.o" "$h/wrong.cpp" \
  "$b/libdiffusion_mixed_mpi.a" "$b/libdiffusion.a" "$b/libgrid.a" -o "$h/wrong" </dev/null
if OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE mpirun --bind-to none -n 4 "$h/wrong" </dev/null >"$h/negative.log" 2>&1;then exit 2;fi
grep 'probe.valid' "$h/negative.log"
```

离线复算无需 MPI 作业。绘图用本机科学计算环境的 Matplotlib 与中文字体，可按需更换解释器。字体和软件版本变化时 PNG 文件可能不同。

```bash
d=evidence/mixed-light
out="$b/replay-light"
python3 -B tests/mixed_light_records.py -v
for phase in first repeat small; do
  opts=()
  if [[ "$phase" != first ]]; then opts=("--$phase"); fi
  python3 -B scripts/mixed_light_report.py "$d/$phase" "$out/$phase" "${opts[@]}"
  for table in summary batches compare; do
    cmp "$d/$phase/$table.csv" "$out/$phase/$table.csv"
  done
done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_light_plot.py \
  "$out/first/summary.csv" "$out/repeat/summary.csv" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
echo "Matched nine CSVs and figure"
```

若要重新测速，确认八个可用 CPU 分属不同核心，调整 `cpus` 后在低负载时执行。输出放在新目录，不覆盖存档。

```bash
dst=$(mktemp -d "$b/light.XXXXXX")
cpus=(0 2 4 6 8 10 12 14)
for phase in first repeat small; do
  opts=()
  if [[ "$phase" != first ]]; then opts=("--$phase"); fi
  python3 -B scripts/mixed_light_run.py "$b" "$dst/$phase" --cpus "${cpus[@]}" "${opts[@]}"
  python3 -B scripts/mixed_light_report.py "$dst/$phase" "$dst/$phase" "${opts[@]}"
done
```
