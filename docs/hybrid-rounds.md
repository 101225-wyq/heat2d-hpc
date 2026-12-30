# 为什么同一算例会出现快轮和慢轮

**2026-12-26 · H39、H40**　2048² 内点、96 步、4 个 MPI 进程、每进程 2 个 OpenMP 线程。慢轮中，最慢工作线程的单位行计算耗时上升，同进程主线程等得更久，邻居更晚收到边界数据。本机的 Linux 非自愿切换和通用缓存未命中计数都解释不了全部慢轮。使工作线程变慢的底层原因仍待验证。

**后续实验**　H41～H42 已完成[单次、周期性与八步分块双向调整复核](hybrid-cadence.md)。本页保留 V3.4 原始结果。

**选择**　需要控制较慢的 10% 求解时，可选 `--schedule adaptive`（V3.4）。三种绑核布局独立编译复核，P90 降低 8.63%～21.76%，中位数上升 1.48%～7.15%。若重视典型耗时，本次同机对照中的 `--schedule adaptive-v3.3` 更合适。未指定调度仍用 `baseline`。

![72 次完整求解按作业和轮次排列，下排为逐轮计算、邻居晚到、切换次数和未命中](../evidence/hybrid-rounds/diagnosis.png)

## 从最慢的工作线程追到邻居

在 [V3.3](hybrid-tail.md) 上单独启动 6 批，每批预热一次再记 12 轮。只按完整推进的进程最大墙钟排序，取最快和最慢各 18 轮，中间 36 轮保留。快、慢是分位分组，尚不能断言存在两个独立的统计分布。六批都出现过慢组样本。另有 36 轮关闭诊断的计时，中位数 84.97 ms，P90 124.34 ms。两组作业相互独立，不能将中位数之差全算到采集开销上。

下表是[分组中位数与全体 72 轮 Spearman 相关](../evidence/hybrid-rounds/groups.csv)。每轮先找出累计计算时间最长的线程 1，配对同一 rank 的线程 0，最后才按组取中位数。最后一列是指标与完整推进耗时的秩相关系数。

| 指标 | 快 18 轮 | 中间 36 轮 | 慢 18 轮 | ρ |
|---|---:|---:|---:|---:|
| 完整求解 ms | 79.02 | 98.18 | 125.82 | 1 |
| 最慢工作线程计算 ms | 73.92 | 84.19 | 125.01 | 0.930 |
| 该线程累计更新行数 | 26232 | 25312 | 25312 | −0.560 |
| 该线程每行计算 μs | 2.83 | 3.28 | 4.94 | 0.923 |
| 该线程屏障等待 ms | 4.43 | 6.47 | 0.29 | −0.521 |
| 同进程主线程屏障等待 ms | 3.37 | 9.70 | 52.01 | 0.834 |
| 同进程主线程交换 ms | 7.21 | 6.49 | 4.19 | −0.417 |
| 各进程 MPI 调用累计时间的均值 ms | 10.47 | 21.49 | 34.05 | 0.937 |
| 各进程接收对端晚到累计时间的均值 ms | 4.81 | 8.76 | 15.62 | 0.888 |
| 八线程合计非自愿切换次数 | 1 | 1 | 2 | 0.286 |
| 最大线程墙钟减 CPU 时间的正部 ms | 0.073 | 0.068 | 0.069 | 0.115 |
| 每次内点更新的总周期 | 2.93 | 3.52 | 4.54 | 0.994 |
| 每周期指令数 IPC | 3.50 | 3.19 | 2.67 | −0.969 |
| 每千次内点更新的 cache-misses | 6.011 | 6.084 | 5.930 | −0.058 |

- **失衡位置**　慢轮中，最慢工作线程做的行略少，单位行耗时增加约 74%。同进程主线程多花了约 49 ms 等待，自己的 MPI 交换耗时反而缩短。其他进程会先走到交换点。只看所有进程的 MPI 均值，容易把这种等待误判成通信链路变慢。各线程时间段重叠，各列中位数不能相加。
- **抢占证据**　[逐轮表](../evidence/hybrid-rounds/rounds.csv)中，慢组 15/18 轮的最慢工作线程没有 Linux 可见的非自愿切换，4/18 轮八线程全为零。Linux CPU 22 在慢组中有 9 轮最慢，其他三颗工作线程所在的逻辑 CPU 也出现过。同一 vCPU 可能受 Windows 调度影响，当前数据不能确认或排除宿主抢占、动态频率、共享资源争用。
- **计数器边界**　周期和指令包括 MPI 轮询与 OpenMP 自旋。等待本身就会抬高总数。通用 cache-misses 与墙钟相关很弱，无法据此排除访存延迟或带宽瓶颈，也不能直接换算 DRAM 字节数。没有足够依据调整分块深度或提高自旋预算。

## 改动与实验

[分行模型](../src/adaptive_policy.hpp)与[执行循环](../src/mpi_hybrid.hpp)只在 V3.3 已进入四步分块、每进程 2 线程、最小分区至少 128 行时启用反馈。仍需进程数大于 1，64～191 步，估算的最大双层线程工作集 `16 × (nx+2) × ceil(ceil(ny/P)/T)` 超过 4 MiB。其他布局、长算例和尾部 1～3 步沿用原分支。

1. 先用 4 步探测得到原始分工。本例原始偏移为正，工作线程比均分多做 8～24 行。再推进两个四步块，若仍有完整块，按实际计算时间调整一次。以后每四块重估一次。96 步共 23 个完整块，在第 12、28、44、60、76、92 步结束时决策。
2. 进程有 n 行，q = ceil(n/2)，偏移 s 表示主线程负责 q−s 行。以窗口内两线程计算时间 P、W 估算单位行成本 `a=P/(q−s)` 和 `b=W/(n−q+s)`。MPI 计时含邻居晚到，先用经验上限 `L=min(exchange,P/12)` 限制其权重。求解 `a·x+L=b·(n−x)`，得到主线程目标行数 `x=(n·b−L)/(a+b)`。
3. 取最近整数后把新偏移限制在 `[−⌊q/4⌋, ⌊q/8⌋]`。变化不足 `⌊q/32⌋` 时不动。本例允许偏移 −64 到 +32 行。负值让主线程接回工作线程的部分行。计时无效则沿用旧值。这些参数是本机实验选择，尚未跨机器标定。
4. 窗口结束时两层数据均已完成交界更新。下一窗口只移动本地分工边界，MPI 邻接关系、消息次数和先后顺序保持不变。不重算试探步，不新增 MPI 集合通信。代价来自分段进入 OpenMP 区域、读时钟、统计和重新划分行。即使不写诊断轨迹，自适应算法自身的测量也在正式计时内。

[候选筛选](../evidence/hybrid-rounds/summary.csv)中每候选 4 批各 8 轮关闭诊断，按四种平衡次序独立启动。另有每候选 16 轮诊断，未混入下表。

| 实验模式 | 说明 | 中位 ms | P90 ms | MAD / 中位数 |
|---|---|---:|---:|---:|
| adaptive-v3.3 | 只用探测分工 | 117.80 | 126.71 | 11.50% |
| nonnegative | 再估一次，允许回到均分 | 92.43 | 127.87 | 15.42% |
| feedback | 再估一次，允许负偏移 | 96.73 | 103.84 | 8.32% |
| periodic | 定期重估，允许负偏移 | 89.63 | 102.65 | 9.70% |

允许主线程接回更多行后 P90 明显下降。单次和定期重估的 P90 只差 1.19 ms，现有结果不足以证明频繁重估优于单次。选择 periodic 做进一步复核。[另起 4 对诊断作业](../evidence/hybrid-rounds/diagnostics.csv)每版 32 轮。最慢工作线程计算从 90.53 降到 78.22 ms，最慢主线程计算从 71.92 升到 77.92 ms，进程平均 MPI 时间从 18.86 降到 17.15 ms，对端晚到从 8.75 降到 7.24 ms。P90 从 131.14 降到 105.50 ms。这些数据用于解释机制，速度结论以下面的独立编译对照为准。

## 独立编译和反例

[独立驱动](../tools/tail_snapshot.cpp)不链接 PMPI 包装器，不读 PMU，不写轨迹。A 取 `36a160a`，B 取 `86059c9` 的两份调度头文件。编译选项、驱动和静态库相同，文件标识记在各目录的 `environment.txt`。每种布局按 AB、BA、BA、AB 次序跑四对作业，每作业预热一次、正式八次，每版每布局 32 次。表内每行只与同一时段、同一布局的 A 对照。分位数用线性插值，MAD 为偏离中位数的绝对值的中位数。

| 布局 | V3.3 → V3.4 中位 ms | P90 ms | P90 降幅 | 相对 MAD | 超过 120 ms |
|---|---:|---:|---:|---:|---:|
| [spread](../evidence/hybrid-rounds/ab-spread/summary.csv) | 83.77 → 88.70 | 124.13 → 99.29 | 20.01% | 5.07% → 10.31% | 7 → 0 |
| [front](../evidence/hybrid-rounds/ab-front/summary.csv) | 81.55 → 87.38 | 113.50 → 103.70 | 8.63% | 7.27% → 6.17% | 3 → 0 |
| [back](../evidence/hybrid-rounds/ab-back/summary.csv) | 83.99 → 85.23 | 128.12 → 100.24 | 21.76% | 7.77% → 9.86% | 9 → 0 |

12 对作业中有 11 对的 P90 下降。沿用上次报告的 120 ms 描述阈值，超过该值的轮数由 19/96 变为 0/96。未按耗时过滤样本。分批内轮次可能相关，单批只有 8 次，不能推断 P99 或保证不再出现超限轮。中位数在三种布局都变慢，相对 MAD 只有一种改善。筛选与独立编译的旧版中位数差异很大，说明快慢轮占比会变，不能跨组拼接加速比。

**试过但未采用的提前停止**　[实验补丁](../evidence/hybrid-rounds/selective.patch)在重估结果大于 −⌊q/8⌋ 时回到探测分工并停止反馈。另起 192 轮，基准仍为 V3.3。降低测量开销有时能改善典型耗时，但在 back 布局放大了 P90。未让此方案进入求解器。

| 布局 | V3.3 → 提前停止中位 ms | P90 ms | 超过 120 ms |
|---|---:|---:|---:|
| [spread](../evidence/hybrid-rounds/gate-spread/summary.csv) | 105.93 → 90.63 | 129.74 → 113.73 | 12 → 1 |
| [front](../evidence/hybrid-rounds/gate-front/summary.csv) | 79.01 → 79.03 | 123.58 → 100.15 | 6 → 1 |
| [back](../evidence/hybrid-rounds/gate-back/summary.csv) | 111.58 → 93.82 | 129.18 → 131.63 | 15 → 11 |

## 测量口径和限制

- [本机环境](../evidence/hybrid-rounds/survey/environment.txt)为 Windows Balanced、WSL2 Ubuntu 24.04、Ryzen 9 8945HX、GCC 13.3、Open MPI 4.1.6。性能实验用 Release C++17、`-O3 -DNDEBUG -fopenmp -ffp-contract=off`，关闭工程显式 SIMD。`taskset`、`OMP_PLACES`、`OMP_PROC_BIND=close`、`OMP_DYNAMIC=false`、`GOMP_SPINCOUNT=300000`，MPI 使用 `--bind-to none`。front、back、spread 分别从 WSL 可见核心取前八、后八和间隔八个，实际编号见各组 `raw/load.csv`。只在启动前 0.5 s 所选 CPU 平均忙度 ≤5%、单核最高 ≤25%、无换页时启动。该门槛仅约束来宾系统启动前的负载。
- 每轮从同一初场出发。取各进程 `MPI_Wtime` 包围推进的最大值。初场重置、启动屏障、最终归约、收集双层和串行比对都在计时外。`time` 跳过诊断采集，仍经过空闲的 MPI 包装分支。`diag` 记录所有线程。预热也验证双层，统计剔除每作业唯一一次预热。
- [诊断驱动](../tools/hybrid_rounds.cpp)通过 [TeamCounters](../tools/team_counters.hpp) 给每个线程附加 `perf_event_open` 事件组。按轮启停，排除内核和 hypervisor，要求 enabled = running > 0、线程身份和采样前后 CPU 一致。计数范围包括用户态等待。`getrusage(RUSAGE_THREAD)` 的 `ru_nivcsw` 是 Linux 可见非自愿切换次数，`CLOCK_THREAD_CPUTIME_ID` 与采样窗口墙钟的差值只是未运行时间的近似。两种时钟独立读取，CPU 超过墙钟的正差另记 `cpu_over_ms`，回放检查偏差不超过窗口的 2%。本机 `sched_schedstats=0`，没有把调度排队时间记为零。参考 Linux v6.18 的 [getrusage 统计](https://github.com/torvalds/linux/blob/v6.18/kernel/sys.c#L1836-L1866)与 [schedstat 字段](https://github.com/torvalds/linux/blob/v6.18/Documentation/scheduler/sched-stats.rst#L190-L198)，未复制内核代码。
- 只有诊断程序包装 `MPI_Sendrecv`，调用 `PMPI_Sendrecv`，以同机 `CLOCK_MONOTONIC` 记录各 rank 入口与返回。每步先从 rank+1 收，再从 rank−1 收。排除空邻居后，按消息次序逐次累加 `max(0, 对端进入时刻 − 本地进入时刻)`，并检查对端进入不晚于本地返回。每轮每进程 192 次，保留逐轮累计与峰值。该差值给出因接收方尚等不到对端发送而无法完成本次调用的时间下界，可能含调度延迟。剩余 MPI 时间仍混有发送、进展、拷贝和等待。多节点时钟未同步，驱动拒绝跨主机采样。
- [采集脚本](../scripts/round_run.py)给出原始 CSV 每类记录字段。`solve` 为完整墙钟和两层差，`mpi` 为进程汇总，`thread` 含单线程周期、切换、计算及屏障等待，`split` 按窗口和 rank 记录分工变化。时间原始单位为秒，PMU 的 enabled/running 为纳秒。[回放脚本](../scripts/round_report.py)核对顺序、轮数、CPU、时钟、行数与每次反馈决定。`rounds.csv` 保留全部 200 轮诊断，`time.csv` 保存 164 轮无诊断计时。另两项独立对照共 384 轮。

## 正确性验证

[双层检查](../evidence/hybrid-rounds/fields.log)包含 11 种布局的 2,514 次调度检查和 4 种布局的 4,838 次分块检查。7,352 次当前层与前一层对串行最大绝对差为 0。另有 748 次实验求解，两层最大差也均为 0。新增[极限分行与时间层测试](../tests/wave_fields.cpp)覆盖奇数行、连续跨块正负移交与不整除的时间步。[纯策略测试](../tests/adaptive_policy.cpp)检查截断、微小变化、异常样本和默认入口。

[10 份收敛表](../evidence/hybrid-rounds/convergence.log)逐字节匹配[解析基准](../evidence/convergence.csv)，N=128 的末阶为 2.00016。小网格收敛不能覆盖新路径，因此再用 N=1024、2×2 的正弦模态触发反馈，将第 94、95 步与 `gᵏ u₀` 比较，`g=1−8r sin²(π/(2N))`，最大误差均为 1.22125×10⁻¹⁵。另查 N=1023 和 1024、65 步的脉冲算例，跨过 4 MiB 门槛，输出均与串行逐字节一致。

[回归与构建日志](../evidence/hybrid-rounds/validation.log)记录 Release 75/75，另开显式 SIMD 106/106，Debug 混合 ASan + UBSan 49/49。7 个自适应入口对 Python 独立公式的 63 次检查最大差 9.72×10⁻¹⁵ 以内，7 次不稳定输入均被拒绝。MPI 下关闭泄漏检测，未运行 ThreadSanitizer。用 `git archive 3b039ef` 的干净副本编译，10/10 项专项通过，6 张逐轮分析表、6 张独立对照表和图逐字节复现。

## 独立复现

在 Heat2D 根目录用 Bash、Python 3.12，绘图另需 Matplotlib。先从存档回放，可在没有 PMU 权限、MPI 环境和 Git 历史的机器上执行。其他字体或 Matplotlib 版本可能影响 PNG 字节。

```bash
set -eo pipefail
data=evidence/hybrid-rounds
out=build-hybrid/round-replay
python3 -B scripts/round_report.py "$data" "$out"
for f in {ab,gate}-{spread,front,back}; do
  python3 -B scripts/tail_snapshot.py "$data/$f" > "$out/$f.csv"
  cmp "$out/$f.csv" "$data/$f/summary.csv"
done
for f in "$data"/*.csv; do cmp "$f" "$out/$(basename "$f")"; done
~/.venvs/science/bin/python -B scripts/round_plot.py "$data/survey" "$out/diagnosis.png"
python3 -B tests/round_records.py -v
```

重新构建并核对两条命令行路径。再在另一目录把 `HEAT2D_SIMD` 切到 ON 跑完整 Release。Debug 消毒器用[同一组编译选项](hybrid-budget.md)，构建目标列表追加 `hybrid_rounds`。

```bash
set -eo pipefail
cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build build-hybrid -j 4
ctest --test-dir build-hybrid --no-tests=error --output-on-failure
(
  export OMP_DYNAMIC=false OMP_WAIT_POLICY=PASSIVE
  for t in 1 2 4 8; do for p in 1 2 3 4; do
    if ((p*t<=8)); then mpirun --bind-to none -n "$p" build-hybrid/adaptive_fields "$t"; fi
  done; done
  for pt in '2 2' '2 3' '3 2' '2 4'; do
    read -r p t <<<"$pt"
    mpirun --bind-to none -n "$p" build-hybrid/wave_fields "$t"
  done
  for mode in adaptive adaptive-v3.3; do for p in 1 2 3 4 8; do
    mpirun --bind-to none -n "$p" build-hybrid/heat2d_hybrid --threads "$((8/p))" \
      --schedule "$mode" verify | cmp - evidence/convergence.csv
  done; done
  for n in 1023 1024; do
    build-hybrid/heat2d_solve pulse "$n" 65 1e-7 > build-hybrid/check-serial.csv
    mpirun --bind-to none -n 2 build-hybrid/heat2d_hybrid --threads 2 \
      --schedule adaptive pulse "$n" 65 1e-7 | cmp - build-hybrid/check-serial.csv
  done
)
```

### 重新测量

> `tail_snapshot.py --build` 及旧版 `git worktree` 对照需要原开发历史。当前快照可直接回放存档，详见[复现范围](evidence.md#snapshot-scope)。

先结束其他编译和测试。下列采集要求 Linux 单机至少 16 个可见核心、taskset、`/proc/pressure/cpu`、GCC、Open MPI 和 Ninja。前三阶段还需逐线程 PMU 事件组权限。权限或事件不足时保留报错，可单独做后面的 A/B 和离线回放。按实填写电源模式，脚本不改变电源配置。采集目录须为新目录。

```bash
set -eo pipefail
trial=$(mktemp -d build-hybrid/rounds.XXXXXX)
power='Windows Balanced'
for stage in survey screen confirm; do
  python3 -B scripts/round_run.py build-hybrid "$trial/$stage" "$stage" --power "$power"
done
python3 -B scripts/round_report.py "$trial" "$trial"
~/.venvs/science/bin/python -B scripts/round_plot.py "$trial/survey" "$trial/diagnosis.png"
```

A/B 需要本地历史含 `36a160a` 且两版共用的源码未改变。`--base` 不可省略，脚本默认基准留给 H38。复测本页数据时先在 `23931e2` 的独立工作树比较 V3.4，再单独在临时工作树复测提前停止补丁。补丁只用于独立计时驱动，勿在主工作区应用。输出目录保留原始记录和各批汇总。

```bash
set -eo pipefail
trial=$(mktemp -d "$PWD/build-hybrid/compare.XXXXXX")
build="$PWD/build-hybrid"
power='Windows Balanced'
compare_layouts() {
  for layout in spread front back; do
    name="$1-$layout"
    python3 -B scripts/tail_snapshot.py "$trial/$name" --base 36a160a \
      --build "$build" --power "$power" --layout "$layout" > "$trial/$name.csv"
    cp "$trial/$name.csv" "$trial/$name/summary.csv"
  done
}
compare_layouts ab
git worktree add --detach "$trial/experiment" 3b039ef
(
  cd "$trial/experiment"
  git apply evidence/hybrid-rounds/selective.patch
  compare_layouts gate
  git apply -R evidence/hybrid-rounds/selective.patch
)
git worktree remove "$trial/experiment"
```

**后续验证**　把单次双向调整和定期调整分别独立编译，交错复测，比较中位数、P90 和超限次数。同时复测不同线程布局及网格。若能获得宿主时间线或同机原生 Linux 环境，再对齐慢线程的运行队列、有效频率和共享资源事件，检查单位行耗时为何上升。
