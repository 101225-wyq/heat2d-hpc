# 从上一步屏障追到本步接收确认

**固定外侧移交 8/8 时，建议在本机这组算例上试用 `--exchange direct-i8-o8-pair --poll-rows 16`。** 内侧各移交 8 行，每步轮询一轮。相对相同行分配的 OpenMP 步末屏障，改用双线程 PairGate 后，两批中位耗时下降 10.06% 和 10.29%，P90 下降 11.30% 和 8.38%。两批分别按完整作业估计，四个节省率区间下界均大于零，复测 P90 下界只有 0.22%。保留通用默认设置。

[上一轮](mixed-arrival.md)改变 rank 3 的移交量时，最晚接收确认的变化常伴随本步起点错开。这次在同一次推进中采集第 n、n+1 步，发现两个现象可以同时成立。进程之间的大部分起步差在上一步到达屏障前就已出现。缩短进程内部两线程的退出间隔，仍然能改善整次求解。

![两批无探针推进耗时与相邻步起步差分解](../evidence/mixed-handoff/comparison.png)

## 只改变一项时能省多少时间

表中时间为每次无探针推进 96 步的中位数 / P90，单位 ms。8/8 和 8/4 表示 rank 0 / rank 3 的主线程分别移交给同伴的独立行数。rank 1、2 始终各移交 8 行。两种同步方式都在持续 96 步的 OpenMP 并行区内运行。

| 方案 | 首批 | 复测 | 命令行的 `--exchange` 值 |
|---|---:|---:|---|
| OpenMP 屏障，8/8 | 1.2445 / 1.9867 | 1.3510 / 2.0798 | `direct-i8-o8` |
| PairGate，8/8 | 1.1194 / 1.7621 | 1.2120 / 1.9054 | `direct-i8-o8-pair` |
| OpenMP 屏障，8/4 | 1.2672 / 1.9962 | 1.3239 / 2.0256 | `direct-i8-o8-4` |
| PairGate，8/4 | 1.1687 / 1.7405 | 1.1483 / 1.8687 | `direct-i8-o8-4-pair` |

同一行分配下，换成 PairGate 的节省率及配对 bootstrap 95% 区间如下。正值表示耗时下降。

| 两端移交 | 批次 | 中位耗时节省率 | P90 节省率 | 作业内更快次数，中位 / P90 |
|---|---|---:|---:|---:|
| 8/8 | 首批 | 10.06% [2.67, 15.10] | 11.30% [2.71, 17.37] | 40 / 37，分母各 48 |
| 8/8 | 复测 | 10.29% [7.79, 19.36] | 8.38% [0.22, 19.64] | 38 / 34 |
| 8/4 | 首批 | 7.77% [4.68, 16.61] | 12.81% [7.20, 20.71] | 43 / 34 |
| 8/4 | 复测 | 13.27% [7.12, 19.10] | 7.75% [−3.01, 16.85] | 42 / 38 |

[完整耗时表](../evidence/mixed-handoff/summary.csv)和[配对对照](../evidence/mixed-handoff/savings.csv)还回答了两个问题。

- **8/4 是否优于 8/8？** 固定 OpenMP 屏障，只把 rank 3 的移交量从 8 行降至 4 行，中位数首批升 1.83%、复测降 2.00%，P90 首批升 0.48%、复测降 2.60%。固定 PairGate，中位数首批升 4.41%、复测降 5.26%，P90 两批降 1.23% 和 1.93%。这八个区间都跨零。8/4 的 P90 点估计两批最低，证据仍不足以在两种行分配间选定赢家。
- **每个时段都改善了吗？** 8/8 下换同步方式，首批两个时段的中位数分别降 7.53%、10.20%，P90 降 5.33%、10.46%。复测中位数分别降 8.11%、13.59%，P90 降 2.61%、16.59%。方向一致，幅度受时段影响。作业内的八次推进只能粗略估算单个作业的 P90，主结论按整批求解计算。

## 实现与同步正确性

[模式和配额](../include/heat2d/mixed_hybrid.hpp)在进入热循环前解析。[推进函数](../src/mixed_hybrid.cpp)为固定分配的两种模式复用已有的 `PairGate`，用编译期参数选择步末同步。仍使用 direct 的投递顺序、向量化切口行、水平边界内核及一次接收检查。外侧 8/8 时主线程 / 同伴的独立行数依次为 25/39、23/39、23/39、23/40。改为 8/4 时仅 rank 3 变为 27/36。主线程另算一或两条切口行。

1. 只有初始线程调用 MPI，符合 MPI_THREAD_FUNNELED。两线程只读旧层中各自所需的数据，写入新层互不相交的行。主线程等接收完成后处理切口，并在步末同步前确认发送完成。
2. 两个线程各有一个 64 字节对齐的原子槽。线程用 release 发布已完成的步号，用 acquire 等待同伴步号达到当前值。所有本步读取、写入都发生在发布前。双方均可安全交换自己的新旧指针，下一步不会过早覆盖仍在读取的时间层。
3. 快线程可以先进入下一步，甚至在慢线程读槽前发布更大步号。因此等待条件为 `done < generation`。若只接受相等，慢线程可能永远错过这一代。每次推进新建同步对象，步号从 1 开始。两线程每步都到达，含无行可算的情况。
4. 只有多进程、每进程恰好两线程、无显式任务的固定循环使用这条路径。单进程沿用原退化路径，其他线程数沿用原同步方式。自旋会持续占用 CPU，不能据此推断超额订阅、跨节点或通用 OpenMP 任务场景也适用。两个同步版本分别编译，实测包含代码布局变化。

## 同一步的起点怎样追溯

[诊断程序](../tools/mixed_hybrid_bench.cpp)先确认四进程共享 Linux 节点和时间命名空间，再采集 CLOCK_MONOTONIC。[抽样规则](../tools/mixed_cut_probe.hpp)按第 1 步开始编号，n 从 offset+1 开始、每次加 8、最多取 95，连同 n+1 一起记录。八个 offset 在不同求解中轮换，合起来覆盖全部 95 种转移。每种转移每模式每批出现 12 次，共 9,120 对相邻步、36,480 对进程步、72,960 条进程时间线。最后一步不会回绕到第 1 步。

[核算脚本](../scripts/mixed_handoff_report.py)对每对相邻步选定两个线程。f 为本步全部八个线程中最早起步者，r 为本步四个主线程中最晚起步者。平局按 rank、线程号取首个。对任一选中线程 i 定义以下时间戳。

| 符号 | 观测事件 |
|---|---|
| Sᵢ | 上一步该进程两个线程中较早的起步 |
| Aᵢ | 上一步该进程两个线程中较晚的屏障到达 |
| Fᵢ | 上一步该进程第一个线程退出同步 |
| Eᵢ | 上一步所选线程自身退出同步 |
| Bᵢ | 本步所选线程起步 |

用 Δ 表示 r 减 f，逐对按整数 ns 验证两个等式。各分量允许为负，避免把抵消项强行归入某个等待阶段。

- 本步起步差 = B(r) − B(f) = ΔA + Δ(F − A) + Δ(E − F) + Δ(B − E)。
- 上步到达时差 ΔA = ΔS + Δ(A − S)。后一项包含计算、通信和到达前的停顿。

O 为四进程中最晚的接收收齐确认。各进程在第 16 条独立行后完成一轮 MPI_Test，若所有真实方向均已完成，取这一轮结束时刻。否则取接收 MPI_Waitall 返回后的时间。有效掩码依次为 1、3、3、2。O 是应用可确认收齐的时刻上界，无法读出报文实际到达时刻。时间表中的 `observed_us` 为 O − B(f)，`after_us` 为 O − B(r)。最晚确认者可以与 r 不同，后一段可能包含多个进程的计算和通信。另沿着真正最后确认的进程分解起步、投递、计算到检查、剩余计算及等待，五项之和也必须等于 O − B(f)。

**一对可手算的记录**　[首批诊断原始数据](../evidence/mixed-handoff/first-probe/steps.csv.gz)中 job 1、slot 8、8/8 OpenMP、步 25 → 26，单位 ns，原点为该次采样的共同起点。

| 所选线程 | A | F − A | E − F | B − E | B |
|---|---:|---:|---:|---:|---:|
| rank 0 同伴，最早 | 244061 | 225 | 0 | 50 | 244336 |
| rank 3 主线程，最晚主线程 | 256307 | 212 | 0 | 50 | 256569 |

上步起步差 12875 ns，上步至到达的时长差 −629 ns，两者合为 12246 ns。同步首退又抵消 13 ns，本步起步差为 12233 ns。最后确认的是 rank 2，确认时刻为 260551 ns。从最早起步到确认用时 16215 ns，从最晚主线程起步到确认用时 3982 ns。把后者记作 rank 3 的 MPI 等待会认错进程。

## 起步错位的主要来源

下面列出 8/8 每批每种同步方式 1,140 对的均值，单位 µs。前两列相加为 ΔA，前三列相加为起步差，最后再加 O − B(r) 为从全体最早起步到收齐的跨度。取整会带来末位偏差。

| 批次和同步 | 上步起点差 ΔS | 到达前时长差 Δ(A−S) | 从到达到本步起步的时长差 Δ(B−A) | 起步差 | O − B(r) |
|---|---:|---:|---:|---:|---:|
| 首批 OpenMP | 16.368 | 1.652 | 0.955 | 18.975 | 6.726 |
| 首批 PairGate | 16.696 | 1.309 | 0.202 | 18.207 | 6.579 |
| 复测 OpenMP | 21.775 | 1.617 | 1.669 | 25.061 | 6.964 |
| 复测 PairGate | 17.132 | 0.587 | 0.182 | 17.900 | 7.129 |

- **错位会延续。** [相邻步汇总](../evidence/mixed-handoff/transitions.csv)中，两批四组的 ΔS 均值与本步起步差均值之比为 81.5%～95.7%。这里按本步起点选两个角色，再回看上一步同两个进程，分量有正有负。该比值描述时间关系，无法估计消除某项后能省多少时间。不同进程可以同时处于不同时间步，跨进程的时间跨度可以大于总耗时除以步数。
- **局部同步确实变快。** [按作业配对的区间](../evidence/mixed-handoff/effects.csv)中，8/8 下同一进程最后到达到首次退出 F−A 的均值从 0.307 降至 0.091 µs、从 0.464 降至 0.092 µs。两线程退出的绝对时间差从 1.236 降至 0.190 µs、从 1.123 降至 0.162 µs，节省量区间分别为 [0.772, 1.409]、[0.846, 1.096] µs。8/4 下两批退出差也分别缩短 0.865、0.799 µs。这些按进程计算的绝对时长，和选中两个线程后相减的有符号差分含义不同。
- **局部改善不能直接换算成通信收益。** 8/8 两批的平均起步差分别缩短 0.768、7.161 µs，区间 [−3.190, 4.845]、[1.839, 12.965] µs。到最晚确认的总跨度分别缩短 0.914、6.997 µs，仅复测区间全正。O − B(r) 两批变化的区间均跨零。8/4 在复测中甚至出现采样收齐跨度增加 1.318 µs，区间跨零。两线程更早退出有助于下一步及时开始，但无法断言 MPI 传输时间下降。
- **值得继续追查内侧进程。** [逐进程统计](../evidence/mixed-handoff/ranks.csv)中，8/8 PairGate 两批最晚起步主线程在 rank 1 或 2 的比例约 67% 和 66%，最晚确认也有约 73% 和 70% 在内侧。最晚起步者与最晚确认者同属一个 rank 的比例为 85.7% 和 89.6%。[诊断作业的快慢各十次](../evidence/mixed-handoff/tails.csv)中，8/8 PairGate 的平均起步差首批为 8.97 和 32.39 µs，复测为 8.73 和 40.43 µs。按已知结果分组只能描述差异。
- **[后续实测](mixed-onset.md)**　固定 8/8 PairGate 与现有绑定，记录连续 16 步，沿相邻 rank 的投递、各方向完成位和同伴到达回溯，用独立无探针批次检验改变发送顺序的效果。两步记录无法判断更早的触发点，也没有宿主调度证据支持虚拟化暂停归因。

## 实验设计和适用范围

- WSL2 Ubuntu 24.04，Ryzen 9 8945HX，GCC 13.3，Open MPI 4.1.6。按 rank 依次将主线程 / 同伴绑定至 0/2、4/6、8/10、12/14，按线程调用 sched_setaffinity 并复核。OMP_WAIT_POLICY=ACTIVE。Release 为 -O3、严格警告、-ffp-contract=off，HEAT2D_SIMD=OFF 仍保留本实验专用 AVX2 内核。每批保存环境和程序 SHA256。
- N=256 个区间，257×257 节点，α=k=1，h=1/256，Δt=h²/8。[DRNR](../tools/mixed_cases.hpp)为左定温 20、右 Robin (2, 0)、下外法向梯度 4、上 Robin (2, 10)。热身 8 步，重新分发同一初值。MPI_Wtime 只计连续推进 96 步，取四进程历时的最大值。分发、汇集、串行校验和文件输出均在计时外。
- [作业设计](../scripts/mixed_handoff_run.py)按每 24 个作业覆盖四组全排列，位置和相邻顺序均衡。每批 48 个无探针作业，分两个时段，每作业每组 8 次，共 3,072 次正式求解。每两个作业交错插入一个新启动的诊断作业，每组 4 对开关采样求解，开关先后均衡，两批各有 24 个诊断作业，共 768 次开、768 次关。保留所有已启动作业及慢轮。
- 每个作业前采样 0.4 s，要求目标 CPU 平均忙碌率 ≤5%，单核和同核另一逻辑 CPU 各自峰值 ≤25%，其他可见 CPU 合计 ≤1.5 核。144 个作业共检查 157 个窗口，放行时四项最高值约为 2.22%、17.78%、7.32% 和 1.17 核。此检查仅反映启动作业前 WSL 来宾系统中的负载。
- 中位数和 P90 按整批每组 384 次计时排序，在 (n−1)p 处线性插值。节省率 = 100 × (参照耗时 − 方案耗时) / 参照耗时。每批分时段有放回抽取完整作业，四组共享抽样编号，3,000 次重算取 2.5%～97.5% 分位。诊断数据按每批 24 个完整作业配对重抽，每次开启采样的求解包含的 11 或 12 对采样按实际数量累计。区间未做多重比较校正。
- [采样开销](../evidence/mixed-handoff/overhead.csv)按同一诊断程序的开关组估计。中位耗时变化 −5.22% 至 +1.75%，P90 变化 −13.80% 至 +5.30%。复测 8/8 PairGate 的 P90 变化区间为 [−28.22%, −3.07%]，诊断可能改变时序。负值不能视为采样带来的稳定加速。无探针与诊断程序独立编译，后者只分析时间关系。

## 数值与工程验证

算法、采样与原始证据见本地提交 `bb6c6dd`。计时前先跑 14 项定向测试及额外 8×1，复查四种模式的解析解、旋转、PMPI 和热量。详见[验证日志](../evidence/mixed-handoff/validation.log)。

- [PMPI 审计](../evidence/mixed-handoff/poll.csv)在原绑定、无 profile 下核对请求槽及逐步调用量。每个模式各 rank 的 MPI_Test 为 96、192、192、96，共 576 次，无额外轮询。数字针对这组算例，薄分区可能到不了检查点。
- 4,608 次求解的第 95、96 步两层相对串行最大绝对差均为 0。另从同一初值重启，逐个比较连续推进 1 到 96 步的双缓冲结果，覆盖跨步同步和奇偶换层。四组[特征函数网格加密](../evidence/mixed/convergence.csv)和[旋转验证](../evidence/mixed-hybrid/rotation-check.csv)与基准逐字节一致，末级最大范数和 L2 阶为 2.00012 和 2.00049，旋转最大误差 3.56×10⁻¹⁵ 以内。
- [独立热量核算](../tests/mixed_heat.hpp)按边界半格、角点四分之一格积分，由旧温度单独计算外流功率，包含定温角点热库补偿。核对 |Eⁿ⁺¹ − Eⁿ + Δt Qⁿ| 和 |Eᵐ − E⁰ + ΣΔt Qⁿ|。四种实现各核两种尺度、两种布局、96 步，共 1,536 个热量步。[目标 DRNR](../evidence/mixed-handoff/heat.csv)最大单步和累计残差分别为 7.29×10⁻¹⁶ 和 9.71×10⁻¹⁶。
- 1×8、2×4、3×2、4×2、4×1、8×1 各 29 个模式，共 334,488 对场比较，最大差为 0。104,400 个热量步和 8,787 个有效子域中，单步、子域和累计最大残差为 5.14×10⁻¹⁵、3.09×10⁻¹⁵ 和 2.39×10⁻¹⁴。要求场差 ≤10⁻¹²，单步与子域残差 <10⁻¹²，累计 <10⁻¹¹。
- 严格 Release 一次通过 198/198，其中 hybrid_reference 用时 199.52 s，原时限 240 s。SIMD 和 ASan + UBSan 构建分别通过 10/10 定向测试。后者关闭 MPI 退出时的泄漏检查。干净归档重建通过 11/11，两个可执行文件、七张统计表和对照图按字节一致。离线测试覆盖 95 种转移、先后次序反转、同线程跨步重叠错误、非法完成位、缺失记录及轮询量篡改。

## 复现

**快速检查**　已有下方 Release 构建时，可以先跑一对 8/8。每行依次输出标签、配置、推进秒数、含分发汇集的秒数和新旧两层最大绝对差。末两列应 ≤10⁻¹²。干净归档的单次试跑中两行末两列均为 0，PairGate 耗时 1.157 ms，OpenMP 屏障 1.019 ms，顺序与整批中位数相反。这种单次结果仅供检查命令和场差，不纳入正式作业。

```bash
set -eo pipefail
b=build-par
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=ACTIVE
mpirun --bind-to none -n 4 "$b/mixed_hybrid_bench" 0 0 2 4 6 8 10 12 14 \
  256:DRNR:direct-i8-o8:16:plain 256:DRNR:direct-i8-o8-pair:16:plain
```

**离线重算**　在项目根目录使用 Python 3.12。绘图需 Matplotlib 与中文字体，图像字节对比仅用于相同字体及版本。表格复算仅依赖标准库。

```bash
set -eo pipefail
b=build-par
python3 -B tests/mixed_handoff_records.py -v
d=evidence/mixed-handoff
out="$b/handoff-replay"
python3 -B scripts/mixed_handoff_report.py "$d" "$out"
for t in summary overhead transitions tails ranks savings effects; do cmp "$d/$t.csv" "$out/$t.csv"; done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_handoff_plot.py "$out" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
echo "Matched 7 CSVs and figure"
```

**重新采集**　需要原 CPU 集合、AVX2、Linux、Bash、Ninja、CMake、Open MPI 和 OpenMP。程序每个作业最多等待 4,500 个窗口。脚本将新结果保存在独立目录。cmp 针对本机工具链，跨平台按误差阈值复核。重新计时时完成掩码、分位数和快慢顺序允许变化。

```bash
set -eo pipefail
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 6
ctest --test-dir "$b" --no-tests=error --output-on-failure -j 18
OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE OMP_PROC_BIND=FALSE \
  mpirun --bind-to none -n 8 "$b/mixed_hybrid_tests"
h=$(mktemp -d "$b/handoff.XXXXXX")
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=ACTIVE
mpirun --bind-to none -n 4 "$b/mixed_hybrid_tests" --handoff-audit 0 2 4 6 8 10 12 14 > "$h/poll.csv"
PYTHONPATH=scripts python3 -B -c 'import sys,mixed_handoff_report as r; r.base.verify_poll(r.Path(sys.argv[1]),r.MODES)' "$h/poll.csv"
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE
for mode in direct-i8-o8 direct-i8-o8-4 direct-i8-o8-pair direct-i8-o8-4-pair; do
  OMP_WAIT_POLICY=ACTIVE mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$mode" --cpus 0 2 4 6 8 10 12 14 > "$h/heat-$mode.csv"
  cmp evidence/mixed-handoff/heat.csv "$h/heat-$mode.csv"
  echo "Matched heat $mode"
done
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=PASSIVE
for mode in direct-i8-o8 direct-i8-o8-4 direct-i8-o8-pair direct-i8-o8-4-pair; do
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" --poll-rows 16 verify > "$h/eigen-$mode.csv"
  cmp evidence/mixed/convergence.csv "$h/eigen-$mode.csv"
  python3 -B tests/mixed_rotation.py "$b" --exchange "$mode" --poll-rows 16 > "$h/rot-$mode.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$h/rot-$mode.csv"
  echo "Matched rotation and eigen $mode"
done
cp "$h/heat-direct-i8-o8-4-pair.csv" "$h/heat.csv"
python3 -B scripts/mixed_handoff_run.py "$b" "$h" first repeat
python3 -B scripts/mixed_handoff_report.py "$h" "$h"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_handoff_plot.py "$h" "$h/comparison.png"
cat "$h/summary.csv" "$h/savings.csv"
```

[采集环境与原始记录](../evidence/mixed-handoff/) · [离线测试](../tests/mixed_handoff_records.py) · [绘图脚本](../scripts/mixed_handoff_plot.py) · [验证日志](../evidence/mixed-handoff/validation.log)
