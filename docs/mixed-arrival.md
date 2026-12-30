# 外侧移交行数改变时，接收和屏障谁先完成

**本轮保留默认配置。** 固定内侧各移交 8 行后，外侧从 0/0 增至 8/8 会缩短外侧两线程的平均到达差，但其他进程或同伴可能成为最晚到达者。预选 8/4 相对 8/8，首批中位耗时下降 0.74%、P90 上升 1.10%，复测中位耗时上升 0.92%、P90 下降 3.21%。四个节省率区间都跨零。最晚确认收齐的变化主要伴随本步起点错开，仍需追踪相邻时间步才能定位更早的触发源。

![两批无探针耗时和外侧两进程的独立采样](../evidence/mixed-arrival/comparison.png)

## 固定条件与优化假设

[上轮九组实验](mixed-split.md)中，内侧各移交 8 行、外侧都不移交的方案相对内外各 8 行，一批中位耗时略降但 P90 变长，另一批方向相反。本轮固定 rank 1、2 各移交 8 条独立行，下文以 **rank 0 / rank 3** 标记两端的移交量。始终使用 direct 的通信顺序、向量化切口和水平边界内核。

| 两端移交 | rank 0 主 / 同伴 | rank 1、2 各自主 / 同伴 | rank 3 主 / 同伴 |
|---|---:|---:|---:|
| 0 / 0 | 33 / 31 | 23 / 39 | 31 / 32 |
| 4 / 4 | 29 / 35 | 23 / 39 | 27 / 36 |
| 8 / 8，预定参照 | 25 / 39 | 23 / 39 | 23 / 40 |
| 8 / 4，预定候选 | 25 / 39 | 23 / 39 | 27 / 36 |

表中只计独立行。每个外侧主线程另算一条切口行，每个内侧主线程另算两条。rank 0 拥有 65 行，其余各 64 行。底部 Neumann 物理边界位于 rank 0 的主线程，顶部 Robin 物理边界位于 rank 3 的同伴。即使两端都给出 8 行，rank 3 的同伴也要承担 40 行。**事前假设**是让 rank 3 少交 4 行可以减轻同伴晚到，同时维持 rank 0 的主线程减负。代价是 rank 3 的主线程要多做 4 行，可能更晚进入接收等待。

[模式定义](../include/heat2d/mixed_hybrid.hpp)增加了 `direct-i8-o8-4`，例如 `--exchange direct-i8-o8-4 --poll-rows 16`。[推进实现](../src/mixed_hybrid.cpp)在集体检查选项后，根据是否为最后一个进程选 4 或 8 行。只在进入循环前改变两线程的分界。四组共用一次编译的热循环，主线程负责全部 MPI 和切口，读旧层并写新层，等待发送结束后两个线程经同一 OpenMP 屏障交换时间层。仍保留窄分区上限和非双线程退化行为。未改变默认入口。

## 四个时刻怎么读

1. 主线程计算完前 16 条独立行后，对每个真实接收执行一次 MPI_Test。最少仍有 23 条独立行，所以各方案都到达这处检查点。按 rank 的调用量为 96、192、192、96，共 576 次。[PMPI 审计](../evidence/mixed-arrival/poll.csv)独立检查逐步请求槽及调用量，不把返回完成数当作调用量。
2. [诊断程序](../tools/mixed_hybrid_bench.cpp)在抽中的时间步记录整轮检查结束时刻 `sweep_ns` 和完成掩码 `done_mask`，位 0 对应 rank+1，位 1 对应 rank−1。四个 rank 的有效掩码依次为 1、3、3、2。若全齐，取检查结束时刻作为首次确认收齐的观测值 O，否则取接收 MPI_Waitall 返回后的 `received_ns`，记为 R。部分完成仍要等剩余方向。O 是软件确认完成的时刻上界，无法据此读出物理报文到达时刻。掩码和时钟都由主线程写入[独立缓冲区](../tools/mixed_cut_probe.hpp)，不额外调用 MPI_Test。
3. 记进入接收等待前为 H，主线程和同伴即将进入步末屏障的时刻为 A 和 B。局部到达差为 A−B，正数表示主线程晚到。两侧在屏障外读时钟，不能由此反推运行库内部计数。**同伴已到时的接收等待**计作 max(0, R−max(H,B))，它是同伴等待过程中与接收 Waitall 相交的时长，含函数开销。Waitall 本身较长也可能与同伴计算重叠。
4. [按进程的时间表](../evidence/mixed-arrival/timing.csv)将 O、A、B 分别减去本进程主线程当步起点。peer_us 含两线程起步差，peer_run_us 单独用同伴自己的起点计算。若同伴先开始，不能把这两列混用。每个模式每批每个 rank 有 1,152 个样本。诊断使用 CLOCK_MONOTONIC，运行前验证同一节点及同一时间命名空间，采样后统一原点。

**外侧进程的实测时间线**　每格为首批 / 复测的平均值（µs）。表内三列依次为从本进程主线程开始到首次确认收齐、主线程到达屏障、同伴到达屏障的时间。

| 移交 | rank | 确认收齐 O | 主线程 A | 同伴 B | 主线程晚到比例 |
|---|---:|---:|---:|---:|---:|
| 0 / 0 | 0 | 8.63 / 8.56 | 11.03 / 11.80 | 5.92 / 6.34 | 97.0% / 96.8% |
| 0 / 0 | 3 | 10.23 / 9.79 | 12.51 / 11.68 | 6.24 / 5.55 | 96.8% / 95.9% |
| 4 / 4 | 0 | 9.68 / 8.19 | 11.61 / 10.77 | 7.14 / 6.47 | 93.8% / 94.5% |
| 4 / 4 | 3 | 9.74 / 9.89 | 11.76 / 11.40 | 6.67 / 5.86 | 91.1% / 93.5% |
| 8 / 8 | 0 | 9.22 / 8.84 | 10.82 / 10.73 | 7.26 / 7.90 | 82.6% / 82.1% |
| 8 / 8 | 3 | 8.75 / 9.25 | 10.64 / 10.78 | 7.63 / 7.14 | 75.2% / 82.0% |
| 8 / 4 | 0 | 8.78 / 8.81 | 10.23 / 10.42 | 7.17 / 6.96 | 81.9% / 85.5% |
| 8 / 4 | 3 | 8.49 / 9.34 | 10.64 / 10.84 | 6.71 / 6.55 | 90.5% / 93.6% |

- 两端移交从 0/0 增至 8/8，rank 0 的平均 A−B 从 5.11 / 5.46 降到 3.56 / 2.83 µs，rank 3 从 6.28 / 6.13 降到 3.00 / 3.64 µs。两端中至少一个线程为八线程中最晚到达者的比例从 52.5% / 54.1% 降到 30.6% / 28.0%。与此同时，全体同伴中的最晚到达严格晚于所有主线程的比例从 15.1% / 19.4% 增至 32.2% / 35.2%。这里外侧占比含并列，按线程计的最晚比例不能直接相加。
- **候选减轻了同伴负担，也增加了主线程的工作量。** 把 rank 3 从 8 行调回 4 行，同伴晚到量 max(0,B−A) 在全部采样步上的均值由 0.748 / 0.615 降到 0.365 / 0.269 µs。主线程晚到比例则由 75.2% / 82.0% 升至 90.5% / 93.6%。接收 Waitall 总历时均值由 3.62 / 4.21 降至 2.95 / 3.51 µs，同伴已经到达时的重合段却仅从 2.44 / 3.08 变为 2.55 / 3.06 µs。缩短的等待很大一部分原本可以与同伴计算并行。

### 四个进程的最晚到达如何变化

设 t₀ 为该步八个线程起点的最小值，`O*`、`R*`、`A*`、`B*` 分别取上述各事件跨四个进程的最大值。到最晚到达的跨度可以精确拆为

```text
max(A*,B*) − t₀ = (O* − t₀) + (R* − O*) + (A* − R*) + max(0, B* − A*)
```

四项依次为最晚确认收齐、随后到最晚接收等待返回、再到最晚主线程到达、同伴额外推迟的时间。第二项可能包含轮询之后的独立行计算。不同项的最大值可能来自不同 rank。跨进程取最大值用于描述这一时间步，代码只在进程内部做线程同步。相邻步在进程间可能重叠，不能把 12 个采样步的跨度直接乘 8 当作整次推进耗时，也不能把各阶段 P90 相加。

**追溯最晚确认收齐的进程**　对每个采样步找出 O 最大的进程，精确并列时取编号小者。将该进程的 O−t₀ 分成主线程起步滞后、收发投递、投递后至检查结束、检查后剩余独立行和接收等待。若检查已经收齐，最后两项记 0。在[配对区间表](../evidence/mixed-arrival/path_effects.csv)里，正值为 8/4 相对 8/8 节省的微秒数。

| 8/4 相对 8/8 节省量（µs/采样步） | 首批 | 复测 |
|---|---:|---:|
| 最晚确认收齐 O\*−t₀ | +1.161 | −1.746 |
| 其中该进程主线程起步滞后 | +1.085 | −1.399 |
| 其中投递、至轮询结束、剩余行之和 | −0.220 | −0.079 |
| 其中仍需等待收齐的区间 | +0.295 | −0.268 |
| 同伴额外推迟到达 | +0.242 | +0.619 |
| 到最晚线程到达的总跨度 | +1.117 | −0.931 |

起步滞后的节省量区间为 [−0.940, +3.059] 和 [−3.882, +0.885] µs，收齐跨度节省量区间为 [−1.159, +3.395] 和 [−4.415, +0.775] µs。表中的起步差提供了排查方向，尚不能确定它源自前一步的屏障、调度暂停还是其它因素。

**换一个起点交叉检查**　不依赖选中哪个进程，改用四个主线程最晚开始本步的时刻 L。首批 8/8 → 8/4 的 L−t₀ 由 15.828 降至 14.618 µs，复测由 15.015 升至 16.592 µs。剩余 O\*−L 则从 6.758 到 6.807、6.701 到 6.869 µs，两批方向相同。最晚收齐的首批优势和复测劣势，在最后一名主线程进入本步时已能看见。[后续实验](mixed-handoff.md)采集连续相邻步，把同一线程上一步的退出与本步起点配对，并在两种行分配下对比步末同步方式。

[阶段均值与快慢组](../evidence/mixed-arrival/path.csv)按每种方案的 96 次开采样求解取最快、最慢各 10 次，分别含 120 个采样步。[各进程快慢组](../evidence/mixed-arrival/tails.csv)逐个 rank 报告同一子集。[方向反转表](../evidence/mixed-arrival/reversal.csv)按同一作业、轮次、步号相位配对，按该对采样求解的总推进时间谁更短分组，再看各阶段平均节省量。这些组由结果划分，只用于定位伴随变化。两次求解经历的系统状态不同，不能把其中某阶段的差异解释成独立因果效应。

## 无探针实际推进及采样开销

下表按 [summary.csv](../evidence/mixed-arrival/summary.csv) 列出 96 步推进的中位数和 P90，单位 ms，越小越快。每格统计 384 次独立于采样程序的推进。

| rank 0 / rank 3 | 首批中位 | 首批 P90 | 复测中位 | 复测 P90 |
|---|---:|---:|---:|---:|
| 0 / 0 | 1.1713 | 1.6426 | **1.2470** | **1.7454** |
| 4 / 4 | **1.1003** | **1.5865** | 1.2688 | 1.7937 |
| 8 / 8 | 1.1462 | 1.6041 | 1.2503 | 1.8456 |
| 8 / 4 | 1.1377 | 1.6218 | 1.2617 | 1.7864 |

- [配对节省率](../evidence/mixed-arrival/savings.csv)中，8/4 对 8/8 的首批中位数和 P90 的 95% 区间依次为 [−3.21%, +5.56%]、[−5.37%, +5.64%]，复测为 [−5.69%, +5.41%]、[−1.73%, +9.27%]。首批 4/4 两项最快，复测 0/0 两项最快。这两项是探索性观察，不另选赢家。
- **原来的 0/0 对 8/8 也出现了反转。** 首批 0/0 的中位数和 P90 分别慢 2.18% 和 2.40%，复测分别快 0.26% 和 5.43%。在采样配对中，两批 0/0 比 8/8 快的子集，最晚收齐时间平均提前 3.47、2.25 µs。较慢子集平均推迟 5.18、5.55 µs，其中对应进程起步推迟 4.13、5.12 µs。按全部采样步统计，0/0 的最晚到达跨度两批都长于 8/8，和无探针的排序并不完全一致。采样结果可以解释局部的时间关系，不能直接还原无探针求解中每一个慢轮。
- [采样扰动](../evidence/mixed-arrival/overhead.csv)按同一诊断程序的开关样本计算。各组中位耗时变化范围 −9.85% 至 +5.82%，P90 为 −11.32% 至 +3.49%，区间都跨零。负值不能证明采样提速，区间也未排除显著扰动。性能决策只使用独立无探针程序。

## 实验设计与限制

- 固定 WSL2 Ubuntu 24.04、Ryzen 9 8945HX、GCC 13.3、Open MPI 4.1.6。四个 rank 的主线程 / 同伴 CPU 依次为 0/2、4/6、8/10、12/14。按线程调用 sched_setaffinity 并复核，OMP_WAIT_POLICY=ACTIVE。Release 使用 -O3、严格警告与 -ffp-contract=off，HEAT2D_SIMD=OFF 保留实验专用 AVX2 内核。环境与二进制 SHA256 存在各批次 environment.txt。
- N=256 个区间即 257×257 节点，α=k=1，h=1/256，Δt=h²/8。[DRNR 初边值](../tools/mixed_cases.hpp)依次是左定温 20，右 Robin (2, 0)，下外法向梯度 4，上 Robin (2, 10)。同一初值热身 8 步，重新分发后推进 96 步。每次取四进程 MPI_Wtime 推进历时的最大值，排除初值分发、汇集、校验和输出。
- [采集计划](../scripts/mixed_arrival_run.py)用四个标签的 24 个全排列平衡每个位置与相邻的有序组合，包含跨轮衔接。每批 48 个无探针作业分两个时段，每作业 8 轮、每轮 4 组，每组 384 次。每两个无探针作业插入一个新启动的诊断作业，各批 24 个。诊断作业内每组依次做 4 对开关采样的求解，开关顺序平衡。抽样间隔 8 步，轮换 8 个起始相位，每组每相位每批 12 次。共 3,072 次无探针、768 次开采样和 768 次同程序关采样的求解，记录 36,864 个进程步。
- [统计与校验](../scripts/mixed_arrival_report.py)用 inclusive 分位数。节省率 = 100 × (参照值 − 方案值) / 参照值。每批按时段有放回抽取完整作业，四组共享相同作业编号，3,000 次重算取 2.5%～97.5% 分位。诊断区间按各批的 24 个完整作业配对重抽。每个区间对应单次比较，未作多重比较校正。不能将同一作业内的求解或同一步的线程视作独立重复。
- 一次未完成采集在第 14 个无探针作业启动前连续 30 次未通过负载门槛。当时 WSL 有其他并行计算任务，整批 13 个无探针作业和 6 个诊断作业在本地单独保留，不进入两批统计。重新采集前扩展检查，每次 0.4 s 窗口要求绑定 CPU 平均忙碌率 ≤5%、单核和同核另一逻辑 CPU 峰值各 ≤25%，其余可见 CPU 合计负载 ≤1.5 个逻辑核。jobs.csv 和 gate.csv 记录通过前的窗口数。已启动的慢轮全部保留。窗口无法保证整个求解期间宿主机空闲。

## 数值与工程验证

算法与原始数据对应本地提交 `2314540`。性能测试前先跑 14 项回归与额外 8×1，核对四组解析解、旋转、逐步热量、接收槽和两层温度场。以下为[验证记录](../evidence/mixed-arrival/validation.log)。

- 144 个独立作业共 4,608 次求解，第 95、96 步两层相对串行的最大绝对差为 0。另从同一初值重启连续推进 1 至 96 步，逐个前缀对比双缓冲的两层。四组[特征函数网格加密表](../evidence/mixed/convergence.csv)和[旋转表](../evidence/mixed-hybrid/rotation-check.csv)与历史基准逐字节相符，最后一级最大范数和 L2 收敛阶为 2.00012、2.00049，旋转最大误差 3.56×10⁻¹⁵ 以内。
- [独立热量核算](../tests/mixed_heat.hpp)按边界半格、角点四分之一格积分，用旧温度独立算外流功率，计入定温角点热库补偿。检查 |Eⁿ⁺¹ − Eⁿ + Δt Qⁿ| 与 |Eᵐ − E⁰ + ΣΔt Qⁿ|。四个实现各复核两种尺度、两种布局、96 步，共 1,536 个热量步。[目标 DRNR](../evidence/mixed-arrival/heat.csv)最大单步残差 7.29×10⁻¹⁶、累计 9.71×10⁻¹⁶。
- 六种组合 1×8、2×4、3×2、4×2、4×1、8×1，每种 27 个模式，共 311,400 对场比较，最大差 0。另核 97,200 个热量步和 8,181 个有效子域。单步、子域、累计最大残差分别为 5.14×10⁻¹⁵、3.09×10⁻¹⁵、2.39×10⁻¹⁴。场差 ≤10⁻¹²、单步与子域残差 <10⁻¹²、累计 <10⁻¹¹。
- Release 共 192 个不同测试，分批通过。先跑除新数据回放以外的 191 项，190 项通过，旧 hybrid_reference 在外部高负载下两次触发 240 s 超时。负载回落后按原时限单测耗时 143.26 s 通过。最后新增回放并复查 cut 和 wave 回放，3/3 通过。开启 SIMD、ASan + UBSan 各复查 10/10，后者关闭 MPI 退出时的泄漏检查。归档新建目录重编 11/11，两程序、八张表、图均按字节复现。
- 正式采集各作业通过时，绑定核心最高平均忙碌率 3.94%，单核最高 21.74%，同核另一线程最高 9.09%。首个作业在第 4,249 个窗口通过。重试旧回归期间暂挂过本项目的负载检查循环，因此窗口数乘 0.4 s 只表示检查用时的近似值。

## 复现

**离线重算**　在项目根目录使用 Python 3.12。绘图需 Matplotlib 与中文字体，图像字节对比仅用于相同字体及版本。表格复算仅依赖标准库。

```bash
set -eo pipefail
b=build-par
python3 -B tests/mixed_arrival_records.py -v
d=evidence/mixed-arrival
out="$b/arrival-replay"
python3 -B scripts/mixed_arrival_report.py "$d" "$out"
for t in summary overhead timing tails path savings path_effects reversal; do cmp "$d/$t.csv" "$out/$t.csv"; done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_arrival_plot.py "$out" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
echo "Matched 8 CSVs and figure"
```

**独立核对起步差**　从两批原始时间线重算 L−t₀ 与 O\*−L（µs）。同一采样步只读取一组四个 rank 的记录。

```bash
python3 -B - <<'PY'
from collections import defaultdict
from itertools import islice
from pathlib import Path
from statistics import fmean
import csv,gzip
for phase in ("first","repeat"):
    spans = defaultdict(list)
    with gzip.open(Path("evidence/mixed-arrival")/(phase+"-probe")/"steps.csv.gz","rt") as f:
        rows = csv.DictReader(f)
        while group := list(islice(rows,4)):
            assert [int(r["rank"]) for r in group]==[0,1,2,3]
            assert len({(r["job"],r["slot"],r["mode"],r["step"]) for r in group})==1
            origin = min(int(r[k]) for r in group for k in ("begin_ns","peer_begin_ns"))
            last_start = max(int(r["begin_ns"]) for r in group)
            observed = max(int(r["sweep_ns" if int(r["done_mask"])==mask else "received_ns"])
                           for r,mask in zip(group,(1,3,3,2)))
            spans[group[0]["mode"]].append((last_start-origin,observed-last_start))
    for mode in ("direct-i8-o8","direct-i8-o8-4"):
        assert len(spans[mode])==1152
        print(phase,mode,*(round(fmean(col)/1000,3) for col in zip(*spans[mode])))
PY
```

**重新采集**　需要原 CPU 集合、AVX2、Linux、Bash、Ninja、CMake、Open MPI 和 OpenMP。程序每个作业最多等待 4,500 个窗口。脚本将新结果保存在独立目录。cmp 针对本机工具链，跨平台按误差阈值复核。重新计时时完成掩码、分位数和快慢顺序允许变化。

```bash
set -eo pipefail
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 6
ctest --test-dir "$b" --no-tests=error --output-on-failure -j 16
OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE OMP_PROC_BIND=FALSE \
  mpirun --bind-to none -n 8 "$b/mixed_hybrid_tests"
h=$(mktemp -d "$b/arrival.XXXXXX")
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=ACTIVE
mpirun --bind-to none -n 4 "$b/mixed_hybrid_tests" --arrival-audit 0 2 4 6 8 10 12 14 > "$h/poll.csv"
PYTHONPATH=scripts python3 -B -c 'import sys,mixed_arrival_report as r; r.verify_poll(r.Path(sys.argv[1]))' "$h/poll.csv"
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE
for mode in direct-i8-o0 direct-i8-o4 direct-i8-o8 direct-i8-o8-4; do
  OMP_WAIT_POLICY=ACTIVE mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$mode" --cpus 0 2 4 6 8 10 12 14 > "$h/heat-$mode.csv"
  cmp evidence/mixed-split/heat.csv "$h/heat-$mode.csv"
  echo "Matched heat $mode"
done
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=PASSIVE
for mode in direct-i8-o0 direct-i8-o4 direct-i8-o8 direct-i8-o8-4; do
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" --poll-rows 16 verify > "$h/eigen-$mode.csv"
  cmp evidence/mixed/convergence.csv "$h/eigen-$mode.csv"
  python3 -B tests/mixed_rotation.py "$b" --exchange "$mode" --poll-rows 16 > "$h/rot-$mode.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$h/rot-$mode.csv"
  echo "Matched rotation and eigen $mode"
done
cp "$h/heat-direct-i8-o8-4.csv" "$h/heat.csv"
python3 -B scripts/mixed_arrival_run.py "$b" "$h" first repeat
python3 -B scripts/mixed_arrival_report.py "$h" "$h"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_arrival_plot.py "$h" "$h/comparison.png"
cat "$h/summary.csv" "$h/savings.csv"
```

[采集环境与原始记录](../evidence/mixed-arrival/) · [离线测试](../tests/mixed_arrival_records.py) · [绘图脚本](../scripts/mixed_arrival_plot.py) · [验证日志](../evidence/mixed-arrival/validation.log)
