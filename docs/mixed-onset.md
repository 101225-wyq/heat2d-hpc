# 连续 16 步里，进程起步差从哪里扩大

**保留 8/8 PairGate 的原发送顺序。** 让两个内侧进程先互发时，首批中位耗时和 P90 分别降 0.87% 和 5.63%，复测中位耗时降 0.46%，P90 升 7.30%。三种改法在两次独立测量中的 12 个节省率区间都包含零。没有发现可重复的整体收益。

本轮更有用的结果是把晚到和后续等待连起来。在 407 个窗口内首次越过 20 µs 的样本中，182 次最大的新增时差出现在主线程等同伴到达的阶段。308 次能看到至少一个邻居进入接收等待计时后，发送方仍未发起对应发送。更换两条消息的发送先后无法消除进入本步前已有的滞后。

![正式计时与连续窗口计数](../evidence/mixed-onset/comparison.png)

## 一次晚到是怎样传到邻居的

取[首批诊断原始数据](../evidence/mixed-onset/first-probe/steps.csv.gz)中 job 14、slot 6、offset 4 的原顺序样本。窗口为第 46～61 步。选择这个样本是为了在图上同时看到两个邻居，未按它估计整体收益。

![第 47 到 49 步的实测时间线](../evidence/mixed-onset/example.png)

- **第 47 步**　rank 1 同伴比主线程晚起步 0.101 µs，从起步到到达同步点分别用 32.378 和 12.444 µs。同伴晚到 0.101 + 32.378 − 12.444 = 20.035 µs。该步 rank 1 两个方向在唯一一轮检查时均已确认收齐。
- **第 48 步**　rank 3 最早、rank 1 最晚。起步极差由 7.207 增至 32.346 µs，增加的 25.139 µs 中，同伴晚到差贡献 20.035 µs。rank 0 在 40.064 µs 开始接收等待计时，rank 1 至少到 53.671 µs 才可能发给它。rank 2 开始等待的时间戳为 35.851 µs，rank 1 发给它的第二条消息最早为 54.365 µs。对应差值分别是 13.607 和 18.514 µs。
- **第 49 步**　rank 1 与 rank 0 的起步差从 20.362 缩至 4.043 µs，与 rank 2 的差从 24.112 缩至 3.866 µs。与此同时 rank 3 已在 32.218 µs 起步，四进程的全局极差仍有 31.319 µs。相邻进程变得接近，其他进程仍可能领先。

## 两批无探针实测

每格为中位数 / P90，单位 ms，计时范围是连续推进 96 步。节省率以同批的原顺序为参照，正值表示耗时下降。

| 顺序 | 首批耗时 | 复测耗时 | 首批节省率 | 复测节省率 |
|---|---:|---:|---:|---:|
| 原顺序 | 1.4049 / 2.3760 | 1.3502 / 1.9894 | 基准 | 基准 |
| 内侧优先 | 1.3926 / 2.2422 | 1.3439 / 2.1346 | +0.87% / +5.63% | +0.46% / −7.30% |
| 外侧优先 | 1.3857 / 2.3590 | 1.3578 / 2.0415 | +1.37% / +0.71% | −0.56% / −2.62% |
| 反向 | 1.3907 / 2.2806 | 1.3450 / 2.1528 | +1.01% / +4.01% | +0.38% / −8.21% |

[原始汇总](../evidence/mixed-onset/summary.csv)和[完整配对区间](../evidence/mixed-onset/savings.csv)中，内侧优先的中位数节省率 95% 区间首批为 [−3.17%, 3.37%]，复测为 [−2.63%, 2.36%]。P90 分别为 [−2.26%, 14.45%] 和 [−15.03%, 0.48%]。首批两个时段的 P90 一升一降，复测两个时段都升高。在 48 个作业内分别计算 P90，内侧优先只在 24 和 20 个作业胜出。每作业每组仅 8 次，单作业分位数只作辅助。

**为何改了发送顺序，局部指标会变好，整次时间却没有稳定缩短？** 只换成内侧优先时，rank 1 → 2 从第二条变成第一条，rank 2 → 1 仍排第一。每批各有 1,536 个逐方向采样点。rank 2 在唯一一轮检查时未确认来自 rank 1 的次数，首批由 496 降至 471，复测由 643 降至 501。复测原顺序的 643 次中，526 次可确认在检查结束时对端还未发起对应发送。优先发给内侧也会把另一条消息排到后面。对端开始本步之前的等待、其他链路和线程耗时都可能影响整体结果。采样与正式计时来自不同作业，不能把局部计数之差解释为某一次正式求解加速或变慢的原因。

## 哪些阶段最常出现新增时差

每批有 384 个窗口。表格的统计单位为窗口，首步已高、全程低于阈值、首次越线三者互斥。每个越线窗口只取一次。

| 阈值 | 首步已高 | 全程低于阈值 | 首次越线 | 越线时最晚者在内侧 | 至少一个邻居未确认收齐对应消息 |
|---|---:|---:|---:|---:|---:|
| 15 µs | 292 | 123 | 353 | 170 | 303 |
| 20 µs | 179 | 182 | 407 | 204 | 359 |
| 30 µs | 77 | 309 | 382 | 228 | 350 |

- **同伴晚到是最常见的单项。** [20 µs 逐次分解](../evidence/mixed-onset/crossings.csv)中，首批 90/209、复测 92/198 的最大正项为同伴晚到差，合计 182/407。另有 76 次为主线程计算前 16 行的时段，25 次为轮询后的独立行，18 次为接收等待，17 次为轮询本身。分类依据是有符号时长差，不能把次数换算为总开销占比。个别极端值会改变均值排序，详见[分阈值汇总](../evidence/mixed-onset/onsets.csv)。
- **同伴为什么晚到？** 这 182 次里有 142 次，同伴从开始到到达的时长超过主线程，超出量还大于两线程起步差的绝对值。182 次的时长差中位数为 12.960 µs。这里包括计算期间可能发生的暂停和硬件速度变化。
- **延迟没有稳定集中在内侧。** 首批内侧为 115/209，复测为 89/198。合并后 rank 0～3 各为 95、100、104、108 次。上轮观察所有相邻步中谁最后起步，这里只观察窗口内首次越线的时刻，两个分母不同。
- **邻居具体等了多久？** 407 次中有 330 次可确认至少一个邻居结束轮询时，最晚进程还未发起对应发送。[611 条相邻有向边](../evidence/mixed-onset/chains.csv)中，527 条在轮询时未确认，443 条的接收等待存在发送尚未发起的正时长下界，分布在 308 个不同窗口。仅对这 443 条取中位数为 23.578 µs。其中 427 条能再看到下一步，399 条的两端起步差绝对值减小。选择极差首次变大的时刻后，本就可能出现回落，不能据此证明某种同步优化有效。
- **来宾线程切换证据有限。** [768 个窗口](../evidence/mixed-onset/windows.csv)中只有复测反向组 job 11、slot 26 记录到两次非自愿切换。182 个同伴晚到占首位的事件中，只有 27 个对应同伴整窗的墙钟与 CPU 时间差达到晚到量的一半。计时边界、没有记录到的宿主活动，以及计算速度变化仍有不确定性。不能据此认定其余样本都是纯计算变慢，或排除宿主暂停。

[分类汇总](../evidence/mixed-onset/diagnosis.csv) · [按进程统计](../evidence/mixed-onset/roles.csv) · [逐线程窗口计数](../evidence/mixed-onset/scheduling.csv)

## 固定部分和唯一改动

[上一轮](mixed-handoff.md)发现，用同一对进程回看，上步起点差已占本步起步差均值的很大一部分。两步无法区分差距是逐渐积累，还是在某一步突然扩大。本轮把采样改成连续 16 步，取四个主线程的起步极差 S 作为跟踪对象。上轮 8/8 PairGate 两批中，上一步四主线程起步极差的第 80 百分位约 19.08、19.52 µs。分析前选定 20 µs，另查 15、30 µs。上轮图中以全部八个线程的最早起点为原点，不能将两个指标混用。

首要候选是让内侧 rank 1、2 先互发，检验提前发起中间两条消息能否减轻邻居等待。另两组用于区分对端位置与编号方向。下表写的是先发给谁，第二次发送给另一个邻居。

| 方案 | `--exchange` 值 | rank 1 先发给 | rank 2 先发给 |
|---|---|---:|---:|
| 原顺序 | `direct-i8-o8-pair` | 0 | 1 |
| 内侧优先 | `direct-i8-o8-pair-in` | 2 | 1 |
| 外侧优先 | `direct-i8-o8-pair-out` | 0 | 3 |
| 反向 | `direct-i8-o8-pair-down` | 2 | 3 |

[模式定义](../include/heat2d/mixed_hybrid.hpp)与[推进实现](../src/mixed_hybrid.cpp)将发送方向在进入热循环前解析。仅 4×2 的两个内侧 rank 可以交换顺序。其他进程线程组合按原 8/8 PairGate 路径处理，非双线程、单进程和薄分区沿用原退化规则。四组用同一个已编译的热循环，只有主线程负责 MPI。

[两行 halo 交换](../src/mpi_halo.hpp)始终先投递来自 rank+1、rank−1 的接收请求，再发两条消息。接收槽绑定方向，发送槽按先后分配。发向 rank−1 的总是首行、tag 0，发向 rank+1 的总是末行、tag 1。rank 0 和 3 保留空邻居槽。每步旧层保持只读，接收完成再算切口，发送完成后经 PairGate 同步再换层。每进程主线程都移交 8 条独立行。向量化内核、边界处理、前 16 行后的唯一一次接收轮询均相同。

[PMPI 审计](../tests/mixed_parallel.cpp)在独立程序中按每一步的对端、标签、调用先后和请求地址检查。原绑定四组[记录](../evidence/mixed-onset/poll.csv)各为 96、192、192、96 次 MPI_Test，合计 576 次。未完成的接收留给 MPI_Waitall。两端的 MPI_PROC_NULL 不参加轮询。

## 如何找到第一次拉开差距的时间步

[采样程序](../tools/mixed_hybrid_bench.cpp)验证同一 Linux 节点和时间命名空间，跨进程用 CLOCK_MONOTONIC。每次开启采样仅记录一个 16 步窗口，从第 1、12、23、35、46、58、69、81 步之一开始。各起点每批每模式 12 次，合起来覆盖所有 95 种相邻步转移。有些步在不同求解的窗口中重复观察，不拼接不同求解。两批共 768 个窗口、12,288 个全局步、49,152 条进程时间线、11,520 对相邻步。

1. 对第 n 步的四个主线程取 S(n) = max Bᵢ(n) − min Bᵢ(n)，B 是起步时间。首步已经达到阈值时，记为窗口开始即高，不再挑后面的越线来替代。全程低于阈值的单列。其余取第一处 S(n) < 阈值 ≤ S(n+1)，每窗口至多一次。窗口内首次越线不能证明这是整次求解中的首次异常。
2. 固定第 n+1 步最晚和最早的主线程所在 rank 为 r 和 f，平局按较小编号。记 Δ 为 r 减 f。[逐项核算](../scripts/mixed_onset_report.py)要求 S(n+1) = ΔB(n) + ΣΔ时长，逐事件按整数 ns 精确成立。进程次序可能反转，因此 ΔB(n) 可以为负。表中 `growth_us` 是固定这两个 rank 计算的新增时差，表示 S(n+1) − ΔB(n)。要比较相邻步的全局极差变化，用 `spread_us − prior_us`。
3. 从 B(n) 到 B(n+1) 拆成两次接收投递合计、第一和第二次发送、前 16 行、MPI_Test、剩余独立行、接收等待、切口行、发送等待、到达同步点、同伴迟到、首个线程退出、主线程额外退出、跨步间隔。各时段含打点成本。`dominant` 在逐次记录里选数值最大的有符号分量，汇总表中选平均差最大的分量。两者可能不同。
4. 同伴迟到量 = max(0, 同伴到达 − 主线程到达)。截断前等于同伴起步差加同伴从起步到到达的时长，再减主线程对应时长。主线程这段时间包含收发与切口计算。只在同伴耗时超出量大于两者起步差的绝对值时，归入同伴耗时差占主导的子集。
5. [每线程计数](../tools/mixed_window.hpp)只在窗口两端取 CLOCK_THREAD_CPUTIME_ID、CLOCK_MONOTONIC 和 getrusage(RUSAGE_THREAD)。两个时钟读取位置略有差异。窗口墙钟减线程 CPU 时间只能帮助排查离开 CPU 的可能，不能定位到单步。自旋也累计 CPU 时间，WSL 计账不能替代 Windows 宿主的调度记录。

观测方向时，接收完成掩码的低位代表 rank+1，次低位代表 rank−1。若相应位为 0，仅能说明轮询时尚未确认完成。[逐方向表](../evidence/mixed-onset/links.csv)区分三种情况。在轮询结束前对端已从相应发送调用返回、对端还未开始该发送，或调用前后两个时间戳跨过了轮询结束点。调用返回不能证明数据已经到达。两方向共用接收 Waitall，表里的等待时长按接收进程记录，不能把同一进程两条边的等待相加。

发生越线后，沿第 n+1 步最晚起步的 rank r 向外检查每个真实邻居。令 L 为相应发送调用的下界，第一条取两接收投递后，第二条取第一次发送返回后。H 为邻居开始接收等待前的时间戳，R 为返回后的时间戳。若 L > H，在记录的 [H,R] 区间内至少有 L − H 这段时间发送尚未发起，且 L 必须不晚于 R。该段包含调用前后的打点开销与可能的暂停，不能等同于 MPI 库内部耗时或网络传输时延。若窗口还包含下一步，另查双方起步差的绝对值是否缩小。

## 计时条件与误差控制

- WSL2 Ubuntu 24.04，Ryzen 9 8945HX，GCC 13.3，Open MPI 4.1.6。4 个 MPI 进程各 2 个 OpenMP 线程，rank 0～3 的主线程 / 同伴分别绑定到 0/2、4/6、8/10、12/14，按线程复核，OMP_WAIT_POLICY=ACTIVE。Release 用 -O3、严格警告、-ffp-contract=off。HEAT2D_SIMD=OFF，保留 direct 实验的 AVX2 专用内核。
- [DRNR](../tools/mixed_cases.hpp)为左定温 20、右 Robin (2, 0)、下外法向梯度 4、上 Robin (2, 10)。每轴 N=256 区间即 257 个节点，α=k=1，h=1/256，Δt=h²/8。热身 8 步，重新分发相同初值。以各进程 MPI_Wtime 测得的 96 步推进历时最大值为指标，分发、汇集和校验在外。
- [两批采集计划](../scripts/mixed_onset_run.py)使用四组全排列。每批 48 个无探针作业分两个时段，每时段 24 个，每作业 8 轮，每轮四组各一次，平衡位置和前一组。每两个作业后插入一个独立诊断作业，每组 4 对开关采样的求解，先后均衡。总计 144 个独立启动的 MPI 作业，3,072 次无探针计时和各 768 次开启、关闭采样的诊断求解。
- 每作业前检查 0.4 s 空闲窗口。绑定 CPU 平均忙碌率 ≤5%，单核峰值及同核另一逻辑 CPU 峰值各 ≤25%，其余 CPU 总负载 ≤1.5 核。实测共检查 147 个窗口，通过时各项最高约 0.93%、4.76%、5.00%、1.07 核。全部启动的求解均保留。放行只代表 WSL 来宾作业启动前的负载。
- 无探针每组每批 384 次，分位数按 (n−1)p 线性插值。节省率 = 100 × (原顺序耗时 − 新顺序耗时) / 原顺序耗时。两个时段内分别有放回抽取 24 个完整作业，各组共享抽样编号，3,000 次配对 bootstrap 取 2.5% 和 97.5% 分位。区间未校正多重比较，同一作业的求解或线程不作为独立作业。
- [诊断采样开销](../evidence/mixed-onset/overhead.csv)在同一诊断程序中按 24 个完整作业配对。全部组合中位耗时变化 −0.21% 至 +5.18%，P90 变化 −18.44% 至 +11.50%。复测原顺序的 P90 变化为 −11.11%，95% 区间 [−19.47%, −1.47%]，提示采样对时序有扰动。不可把负值当成探针优化，性能判断只用独立无探针程序。

## 数值与工程验证

核心代码与实测数据对应本地提交 `f241cf9`。计时前 14 项定向回归通过，另查 8×1 和原绑定四种顺序。[完整验证日志](../evidence/mixed-onset/validation.log)包含构建参数、程序摘要、核验及复测记录。

- 4,608 次求解的第 95、96 步两层温度场相对串行最大绝对差为 0。另从同一初值连续推进 1 至 96 步，每个前缀核对两层。四组[特征函数网格加密](../evidence/mixed/convergence.csv)和[旋转验证](../evidence/mixed-hybrid/rotation-check.csv)与基准逐字节一致。末级最大范数与 L2 收敛阶分别为 2.00012、2.00049，旋转最大误差在 3.56×10⁻¹⁵ 以内。
- [独立核算热量](../tests/mixed_heat.hpp)按边界半格和角点四分之一格积分，旧温度算外流功率并计入定温角点热库补偿。核对 |Eⁿ⁺¹ − Eⁿ + Δt Qⁿ| 与 |Eᵐ − E⁰ + ΣΔt Qⁿ|。四组、两种尺度、两种布局、每组 96 步共 1,536 个热量步，[目标 DRNR](../evidence/mixed-onset/heat.csv)最大单步和累计残差分别为 7.29×10⁻¹⁶ 和 9.71×10⁻¹⁶。
- 1×8、2×4、3×2、4×2、4×1、8×1 各 32 个模式，369,120 对场最大差为 0。115,200 个热量步、9,696 个有效子域，最大单步、子域、累计残差分别为 5.14×10⁻¹⁵、3.09×10⁻¹⁵、2.39×10⁻¹⁴。场差要求 ≤10⁻¹²，单步与子域残差 <10⁻¹²，累计 <10⁻¹¹。
- 严格 Release 一次通过 206/206，原 hybrid_reference 用时 217.49 s，时限 240 s。SIMD 和 ASan + UBSan 构建各 10/10，后者关闭 MPI 退出时的泄漏检查。干净归档重建 11/11，两个程序、11 张表和对照图逐字节一致。示例时间线从归档原始数据另行复绘，按字节一致。

**工程决策**　原发送顺序继续作为该工况的基准。当前证据足以解释部分等待怎样出现，未能定位宿主级触发源。暂停小网格排列试验，优先将精力转到非均匀网格的串行离散与守恒验证。若以后能获得原生 Linux 对照或同一虚拟处理器的宿主调度事件，再复查异常窗口。

## 复现

**离线重算**　在项目根目录使用 Python 3.12。绘图需 Matplotlib 与中文字体，图像字节对比仅用于相同字体及版本。表格复算仅依赖标准库。

```bash
set -eo pipefail
b=build-par
python3 -B tests/mixed_onset_records.py -v
d=evidence/mixed-onset
out="$b/onset-replay"
python3 -B scripts/mixed_onset_report.py "$d" "$out"
for t in summary savings overhead onsets crossings chains windows links roles scheduling diagnosis; do cmp "$d/$t.csv" "$out/$t.csv"; done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_onset_plot.py "$out" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_onset_example.py "$d" "$out/example.png"
cmp "$d/example.png" "$out/example.png"
echo "Matched 11 CSVs and both figures"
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
h=$(mktemp -d "$b/onset.XXXXXX")
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=ACTIVE
mpirun --bind-to none -n 4 "$b/mixed_hybrid_tests" --onset-audit 0 2 4 6 8 10 12 14 > "$h/poll.csv"
PYTHONPATH=scripts python3 -B -c 'import sys,mixed_onset_report as r; r.base.verify_poll(r.Path(sys.argv[1]),r.MODES)' "$h/poll.csv"
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE
for mode in direct-i8-o8-pair direct-i8-o8-pair-in direct-i8-o8-pair-out direct-i8-o8-pair-down; do
  OMP_WAIT_POLICY=ACTIVE mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$mode" --cpus 0 2 4 6 8 10 12 14 > "$h/heat-$mode.csv"
  cmp evidence/mixed-onset/heat.csv "$h/heat-$mode.csv"
  echo "Matched heat $mode"
done
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=PASSIVE
for mode in direct-i8-o8-pair direct-i8-o8-pair-in direct-i8-o8-pair-out direct-i8-o8-pair-down; do
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" --poll-rows 16 verify > "$h/eigen-$mode.csv"
  cmp evidence/mixed/convergence.csv "$h/eigen-$mode.csv"
  python3 -B tests/mixed_rotation.py "$b" --exchange "$mode" --poll-rows 16 > "$h/rot-$mode.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$h/rot-$mode.csv"
  echo "Matched rotation and eigen $mode"
done
cp "$h/heat-direct-i8-o8-pair-down.csv" "$h/heat.csv"
python3 -B scripts/mixed_onset_run.py "$b" "$h" first repeat
python3 -B scripts/mixed_onset_report.py "$h" "$h"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_onset_plot.py "$h" "$h/comparison.png"
cat "$h/summary.csv" "$h/savings.csv"
```

[采集环境与原始记录](../evidence/mixed-onset/) · [离线测试](../tests/mixed_onset_records.py) · [绘图脚本](../scripts/mixed_onset_plot.py) · [验证日志](../evidence/mixed-onset/validation.log)
