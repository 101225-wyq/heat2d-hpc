# front 布局下的连续慢轮与八步分块调整时点

**2026-12-26 · H43、H44**　2048 × 2048 内点，96 步，4 个 MPI 进程，每进程 2 个 OpenMP 线程。每轮重置初值和分界，完整执行 12 个八步块。保留 `baseline` 以及 `adaptive` 的现有含义。`adaptive-block8` 仍默认在第 8、24 步末检查分工。

**结论**　`front` 第六个诊断作业的 12 轮全部超过 100 ms。rank 0、2 主线程在首次调整前已经变慢，且 11 轮两次都达到了移交上限。将第二次调整提前到第 16 步没有稳定收益。另做了只改变移交上限的独立对照，详见下表。

![连续慢轮、计算耗时、时点与移交上限对照](../evidence/hybrid-front/front.png)

**后续实验**　[H45～H46 进程与线程换位](hybrid-position.md)用同一组 CPU 区分短时位置关联和线程角色。复现本页原版请使用 `0a0fe07` 独立工作树。

## 连续慢轮从哪里开始

[上轮 front 的 4A](../evidence/hybrid-cadence/paired/front/raw/4A.csv) 按真实执行顺序，第 3～10 次求解都超过 100 ms，涉及全部四种策略。其中八步版前三次为 153.20、116.74、114.74 ms。上轮没有逐线程跟踪，不能倒推出这八次的硬件原因。本轮固定 `front` 指 WSL 可见前 8 组 CPU 各取第一个逻辑处理器。`run_blocks` 模板的 `front=true` 另指提前处理两端的 MPI 边界。两个条件全程固定。

从 [survey](../evidence/hybrid-front/survey/raw) 的 6 个独立作业中取同样没有明显线程计时异常的 d1 与 d6 举例。每个单元格为 12 轮的中位数。每行成本用该窗计算秒数除以本线程实际负责的行数与步数的乘积。并行线程和进程的时间区间互相覆盖，不能求和计算整轮时间。

| 作业及主线程 | 第 1～8 步 µs/行 | 第 9～24 步 | 第 25～96 步 | 主线程计算 ms | 另一线程计算 ms | 主线程整段 IPC |
|---|---:|---:|---:|---:|---:|---:|
| d1 rank 0 / CPU 0 | 2.501 | 2.501 | 2.486 | 59.44 | 62.14 | 4.06 |
| d6 rank 0 / CPU 0 | 4.861 | 4.808 | 4.812 | 104.96 | 66.23 | 2.10 |
| d1 rank 2 / CPU 8 | 2.480 | 2.477 | 2.468 | 58.81 | 62.04 | 4.01 |
| d6 rank 2 / CPU 8 | 4.885 | 4.854 | 4.878 | 106.12 | 69.52 | 2.08 |

1. **计算先变慢**。d6 中两个主线程已占用约 105～106 ms 的计算时间，MPI 内分别仅 4.70 和 3.45 ms。按不同时间窗定位，第一次重分工前就能看到约两倍行成本。两个进程在第 2～12 轮均已把 32 行转给工作线程，保持原上限时，提前第二次估算也没有更多行可交。
2. **等待传到其他进程**。d6 rank 1 的 `MPI_Sendrecv` 累计 42.92 ms，接收源晚进入对应调用约 40.05 ms。rank 3 在 MPI 内 47.90 ms，接收晚到仅 0.57 ms。这里按同机单调时钟对齐对应调用，排除空接收源，取接收源进入时间减本地进入时间的正部。剩余部分还含发送依赖、进度和调用成本，无法从中直接读出传输带宽。按进程看 [ranks.csv](../evidence/hybrid-front/ranks.csv)，按窗口看 [intervals.csv](../evidence/hybrid-front/intervals.csv)。
3. **证据边界**。d6 有 8 轮两个慢主线程均无 Linux 非自愿切换。rank 0、2 主线程的通用 cache misses 每千格点更新从 4.19、4.85 变到 4.60、4.93。IPC 表示整段每周期退休指令数，包含 MPI 和同步。PMU 使用线程用户态事件，要求 enabled 等于 running。现有记录不足以归因某一级缓存、宿主线程抢占、内存带宽或降频。各诊断阶段共 2,112 个线程窗口，311 个窗口的 `CLOCK_THREAD_CPUTIME_ID` 增量超过 `CLOCK_MONOTONIC` 增量 2% 以上，最大差 7.87 ms，集中于 d2～d5。保留这些轮并单列异常，避免用两者相减估计离核时长。

## 调整时点和分行上限分别检验

[筛选表](../evidence/hybrid-front/summary.csv) 中两个面板各有自己的 `8,24` 对照。每方案每面板 4 次独立启动，每次 8 轮，四种顺序 ABDC、BCAD、CDBA、DACB，轮换两个面板的先后。第一组试延后初次或末次调整，第二组试提前末次或增加一次后期检查。按中位数和 P90 各自相对同面板基线的比值，取两者中较大值最小的候选。`8,16` 入选，筛选数据不再用于确认。每个时间列均为基线 → 候选，单位 ms。

| 对照 | 每侧轮数 | 中位耗时 | P90 | 超过 100 ms 的轮数 |
|---|---:|---:|---:|---:|
| 初筛第 2 组，8,24 → 8,16 | 32 | 72.89 → 67.53 | 96.67 → 90.07 | 0 → 0 |
| 独立进程复测，8,24 → 8,16 | 96 | 71.26 → 92.52 | 106.25 → 113.58 | 14 → 36 |
| 同进程交替，8,24 → 8,16 | 64 | 72.54 → 71.79 | 109.12 → 107.49 | 8 → 7 |
| 同进程交替，8,24，允许继续移交 | 96 | 88.13 → 87.90 | 110.67 → 108.58 | 22 → 12 |
| 反转起始顺序，8,24，允许继续移交 | 96 | 86.32 → 90.32 | 119.03 → 119.48 | 24 → 18 |

**时点**　独立复测分为 8 对新作业，按 AB、BA、BA、AB 重复两遍，每个作业只跑一种方案。提前到 16 步的中位数增加 29.82%，P90 增加 6.90%，各自仅 2/8 批更快。作业环境可连续影响十余轮。改用同一个 MPI 作业、按轮交替先后、每批 8 对后，两项分别下降 1.04%、1.50%。逐对仅 32/64 胜，逐一去掉一整批后，P90 只在 1/8 种情况下仍改善。另开的诊断作业中，提前检查后记录到的实际分界变化为 209 次，原时点为 222 次，各有 384 次检查。早检查不保证多移交，单批结果也不足以决定默认值。

**分行上限**　保持第 8、24 步，单独测试 `--relax-cap`。在独立诊断的候选组，192 个进程轮次有 41 个首次达到 32 行上限，26 个第二次实际超过 32 行，其中 21 个达到 64 行。首组正式计时中，中位数和 P90 分别下降 0.26% 和 1.88%，但 P10 从 64.91 增到 67.32 ms。逐对胜 46/96。每次剔除一批后 P90 均改善，中位数只在 5/12 种情况下改善。另开的诊断对照中 P90 从 98.19 增到 101.97 ms，不能用带探针的时间替代正式复验。

**反向复验**　两轮上限实验使用同一个二进制，各 12 批，每批 8 对。第二轮逐批反转第一对的先后顺序。放宽上限后中位数升高 4.63%，P90 升高 0.38%，逐对胜 42/96，去掉任意一批中位数仍更慢。超过 100 ms 的轮次下降，超过 120 ms 的轮次却从 7 增到 9。分界变化有机会缓解持续失衡，短时失衡结束后也可能让工作线程承担过多行。两次测试处于不同时间段，无法把差异都归给先后顺序。

合看这 192 对，中位数 88.13 → 89.49 ms，P90 为 117.38 → 114.72 ms，超过 100 ms 的轮次 46 → 30。**收益集中在部分慢轮，尚未稳定实现双降**。因此保留默认上限，显式选择放宽。下一项可证伪的实验是保持 CPU 集合不变，分别对调进程位置和主线程位置，观察高行成本究竟跟随 CPU、进程编号还是线程角色。

**统计口径**　分位数按每组全部轮次的排序位置 (n−1)p 线性插值。`MAD ratio` 为相对中位数绝对偏差的中位数。100 ms 是本轮用于跟踪连续慢轮的描述阈值，不据此删样。连续长度在作业边界清零。交替组按同一选项的子序列计算，两个观测之间可能穿插另一方案。`saving` 为 1 − 候选/基线，正数表示节省。逐批剔除是敏感性检查，同一作业内的重复并不独立。没有把多次重复当独立样本推断显著性。

## 实现与数值不变量

- [src/mpi_hybrid.hpp](../src/mpi_hybrid.hpp) 的 `Block8Timing` 保存最多三个绝对步数。`--adjust-at` 只接受严格递增的 8 的倍数，范围 8～176。当前路径要求满足混合布局条件，每进程两个线程、最少 128 行、64～191 步、最大线程双缓冲估计超过 4 MiB。不满足时沿用原有回退策略。每次检查后至少剩一个完整八步块，否则跳过。已测窗口真实推进时间，`d.prefix` 记录已推进步数，最后只执行剩余步。完整块始终用 `run_blocks<true,8,true,true>`，不足八步保留 4、2、1 步收尾。
- [src/adaptive_policy.hpp](../src/adaptive_policy.hpp) 的 `feedback_shift` 用本窗主线程和工作线程的每行成本 a、b，求解 `a x + c = b (N − x)` 得到主线程目标行数 x。c 取 MPI 用时与主线程计算用时的 1/12 中较小者，避免晚到等待全部转成额外移交。令 q 为进程拥有行数 N 的向上取半，分界偏移 u 为 q 减去四舍五入后的 x。标准范围为 [−q/4, q/8]，变化小于 q/32 时保持。每轮从 u=0 开始，仅当显式启用 `--relax-cap` 且上一窗口达到正向上限时，才让本次上限到 q/4。若新样本不再支持移交，允许回调。这里 N=512，第一次最多交 32 行，第二次最多合计交 64 行。两种上限都不改变网格归属进程、交换次序和时间层。
- [tests/wave_fields.cpp](../tests/wave_fields.cpp) 交替测试不同偏移、非整除分区和双缓冲奇偶，强制走到双向极值。独立正弦模式用 `(1 − 8 r sin²(π/(2N)))^k` 检查 N=1024 等距网格的第 95、94 步。末时刻及上一层都要通过 1e−12。另以固定物理时间、Δt 随网格间距平方缩小的连续解检查收敛。性能比较只改变工作分配，所有归档轮两层均要求与串行逐点最大差为 0。

## 计时与复现

实测为 Windows Balanced、WSL2 Ubuntu 24.04、Ryzen 9 8945HX、GCC 13.3、Open MPI 4.1.6。`front` 绑定 0/2/4/6/8/10/12/14，OpenMP 固定线程组，`OMP_PROC_BIND=close`，`GOMP_SPINCOUNT=300000`。启动前 0.5 s 平均忙碌率不超过 5%，单 CPU 不超过 25%，无换页，最多 60 次尝试。不能排除启动后的系统负载变化。每个进程作业内各方案预热一轮，计时范围为完整求解，包含分行测量和重分工，取各进程耗时最大值。初值还原、启动屏障、串行参照、收集和逐点校验在计时外。`survey`、`diagnose`、`capdiag` 启用 PMU 与 PMPI，单列诊断，不与正式耗时合并。

从项目根目录回放不依赖 PMU 或 MPI。Python 3.12 可直接生成七份表，绘图需 Matplotlib。`tests/front_records.py` 还会篡改临时副本，验证异常输入能被拒绝。

```bash
d=evidence/hybrid-front
out=build-hybrid/front-replay
python3 -B scripts/front_report.py "$d" "$out"
python3 -B tests/front_records.py -v
~/.venvs/science/bin/python -B scripts/front_plot.py "$out" "$out/front.png"
```

编译和数值对照。开启 SIMD 的完整回归在新构建目录用 `-DHEAT2D_SIMD=ON` 重复。Debug 的 ASan + UBSan 命令参见[混合构建](hybrid-budget.md)，未验证内存泄漏或数据竞争。

```bash
cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build build-hybrid -j 4
ctest --test-dir build-hybrid --no-tests=error --output-on-failure
mpirun --bind-to none -n 2 build-hybrid/wave_fields 2 cadence
build-hybrid/heat2d_solve pulse 1024 65 1e-7 > build-hybrid/ref.csv
mpirun --bind-to none -n 2 build-hybrid/heat2d_hybrid --threads 2 \
  --schedule adaptive-block8 --adjust-at 8,24 --relax-cap pulse 1024 65 1e-7 \
  | cmp - build-hybrid/ref.csv
```

新测量使用独立目录。需要 Linux 至少 16 组可见 CPU、taskset、Open MPI、Ninja，诊断还需可同时读取四个硬件事件。`--power` 仅登记实际电源模式。没有 PMU 时可单跑非诊断阶段，完整重放使用已归档数据。`0cef8f5` 对应时点实验，`603247e` 引入有条件放宽上限。两阶段分别保留二进制标识、构建命令与 CPU 布局，限于各自对照组比较。以下用现有源码重跑全部模式。

```bash
run=$(mktemp -d build-hybrid/front.XXXXXX)
for stage in survey screen confirm diagnose paired cap capdiag repeat; do
  python3 -B scripts/front_run.py build-hybrid "$run" "$stage" \
    --choice 8,16 --power 'Windows Balanced' || break
done
python3 -B scripts/front_report.py "$run" "$run"
```

`scripts/front_run.py` 记录作业顺序，`tools/hybrid_rounds.cpp` 按窗口累加 MPI 时间，`tools/hybrid_adaptive.cpp` 交替执行两种方案。`scripts/front_report.py` 从原始记录重算分行、窗口累计、时点、线程归属、两层误差和分位数，校验完整性。`front.png` 汇总主线程计算与不同调整策略，统计明细见 [batches.csv](../evidence/hybrid-front/batches.csv)、[pairs.csv](../evidence/hybrid-front/pairs.csv) 和 [effects.csv](../evidence/hybrid-front/effects.csv)。

## 验证记录

[完整记录](../evidence/hybrid-front/validation.log) 包含 87/87 项 Release、118/118 项启用 SIMD 的 Release、61/61 项混合 ASan + UBSan。102 个 MPI 作业共 1,224 轮，含 264 轮诊断。两层最大绝对差均为 0。另有 [7,385 次双层检查](../evidence/hybrid-front/fields.log)，最大绝对差 0。离散正弦误差最高 1.22×10⁻¹⁵，20 份[收敛表](../evidence/hybrid-front/convergence.log)与[串行记录](../evidence/convergence.csv)一致，N=128 最大误差 5.687×10⁻⁶，观测阶 2.00016。N=1023、1024 的 12 份 65 步脉冲全场 CSV 与串行逐字节一致。复核全部分区和收敛表的循环见[上一轮命令](hybrid-cadence.md#编译和数值核验)，脉冲对照附加 `--adjust-at 8,16`、`--adjust-at 8,24 --relax-cap`、`--adjust-at 8,16,48 --relax-cap`。
