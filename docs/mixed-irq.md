# 独立计算段突然变慢，虚拟处理器是否暂停了？

**H81～H82 · 2026-12-27 · 源码与采样 da5318d**

固定 DRNR、每轴 256 区间（257 × 257 节点）、96 步、4 个 MPI 进程各 2 个 OpenMP 线程。原版 direct 的 55,793 个稀疏采样段里有 248 个突增。**1 段有来宾线程被抢占的直接证据，1 段表现为用户态周期大幅增加，246 段无法进一步归因。** 这 246 段的指令数都在匹配参照的 1% 内。Windows 和来宾计数提供了可继续排查的线索，仍缺少能覆盖这些微秒级区间、标明同一虚拟处理器何时停跑和恢复的事件记录。

针对能直接控制的工作量，保留 direct 的通信时点、行分配、原 OpenMP 屏障与 CPU 绑定，在切口行和两条水平边界上减少逐点开销。**无采样下 direct-tuned 比 direct 的中位耗时降低 30.53%、35.22%，比上一版 direct-wide 进一步降低 3.68%、7.17%。** 后一个对照的区间估计有部分跨零，保持显式选用。未改变系统调度策略，也没有证据表明优化减少了宿主暂停次数。

![独立计算段与三种内核的实测对照](../evidence/mixed-irq/comparison.png)

## 1　什么情况下可以判断线程被暂停

[前一轮方法](mixed-cpu.md) · [时钟与 PMU](../tools/mixed_cpu_probe.hpp) · [切换事件](../tools/mixed_switch.hpp) · [来宾中断](../tools/mixed_irq_watch.hpp) · [归类](../scripts/mixed_cpu_report.py) · [跨时钟回放](../scripts/mixed_irq_report.py)

### 先核对线程实际执行的计算

只包围独立行的连续计算，主线程进入 MPI_Test 前结束一段，工作线程每步一段。每 16 步测一次，单次求解采 6 步，所有线程同一步采样。每批 48 个独立作业，16 种相位各出现 3 次。每作业按平衡顺序做四轮，每轮覆盖原版和新内核各自的 off、thin、watch。参考值取同批、同版、同档、同进程、同线程、本地行范围完全相同的中位数。

1. 墙钟 $W$ 至少为参照 $W_0$ 的两倍且额外耗时 $E=W-W_0$ 至少 20 µs 才算突增。按 CLOCK_MONOTONIC 将 PERF_RECORD_SWITCH 的切出区间与行循环求交。交集覆盖至少一半 $E$ 才归为切出主导。
2. 若没有交集，线程 CPU 时间扣掉两侧读时钟的完整边缘和参照 CPU 时间后，增量仍须覆盖一半 $E$。再比较用户态周期增量与 $0.5E P_0/W_0$，其中 $P_0$ 为参照周期。达到该门槛说明有明显的执行周期成本，未达到则记为时间与周期不匹配（gap）。其余单列未定。硬件计数按线程分组读取，排除内核和虚拟机监控程序，检查 running 与 enabled 增量相等。计数区间包含读时钟的用户态部分。
3. 线程 CPU 时间是来宾调度器的记账。额外周期可能来自访存等待、流水线停顿等，周期增幅偏低也可能涉及中断、频率变化或虚拟化计数行为。分类不能测出具体的 CPU 频率或宿主暂停时长。

| 原版两批合并，20 µs | 采样段 | 突增 | 切出主导 | CPU 时间和周期同增 | gap |
|---|---:|---:|---:|---:|---:|
| thin | 27,898 | 133 | 1 | 0 | 132 |
| watch | 27,895 | 115 | 0 | 1 | 114 |
| 合计 | 55,793 | 248 | 1 | 1 | 246 |

[全部事件](../evidence/mixed-irq/events.csv)中，246 段各自相对参照的墙钟、线程 CPU 记账和周期倍数取中位数依次为 6.33、5.09、1.16。将门槛改到 10 或 50 µs 时，gap 仍分别占 311/320 和 35/37。[阈值表](../evidence/mixed-irq/spikes.csv)还列出优化版的 55,533 个采样段和 165 次突增，采样改变了被测程序，不能据此推算无采样时的停顿概率。

**两个可复核的反例**　复测作业 42 第 12 次、CPU 0 第 87 步，耗时 113.916 µs，其中 92.205 µs 与非自愿切出重合。复测作业 15 第 20 次、CPU 0 第 66 步，耗时 156.930 µs，周期从参照 10,956 增至 271,129，指令从 45,716 变为 45,717，未见来宾切出。后一段的观测窗口中还有一次 HYP 增量，无法确认其发生在段内。

[阳性校验](../evidence/mixed-irq/controls.csv)单独在 rank 0 工作线程第 32 步加入 300,000 次整数迭代，在 rank 3 主线程第 64 步首段请求睡眠 150 µs。8 次增加计算和 8 次睡眠均正确识别。睡眠只验证来宾可见的切换路径。

## 2　来宾中断与 Windows 调度能解释多少

### 来宾系统

普通用户无法访问当前 WSL 的内核逐事件跟踪目录。watch 在 rank 0 另开一个绑定 CPU 30 的观测线程，连续读取 /proc/interrupts 和 /proc/softirqs。每次记录读前、两文件之间及读后的时间。取被测段开始前已经读完和结束后才开始读的最近完整快照。只比较目标 CPU 上单调计数的增量，未采集的 thin 留空。根据 Linux v6.18 [x86 中断列](https://github.com/torvalds/linux/blob/v6.18/arch/x86/kernel/irq.c#L148-L170)和 [Hyper-V 处理函数](https://github.com/torvalds/linux/blob/v6.18/arch/x86/kernel/cpu/mshyperv.c#L113-L160)，HVS 指 stimer0 定时器中断，HYP 指虚拟机监控程序回调。中断增量表示计次，不能换算成耗时。

从原版 watch 的 114 个 gap 段中，按同作业、同档、同一线程、相同步号和相同行区间，选最近的未重复使用、有效且墙钟低于两倍参照的普通段。要求两段即使将各自宿主窗口两端再放宽 5 ms 也不相交。[逐对证据](../evidence/mixed-irq/pairs.csv) · [配对汇总](../evidence/mixed-irq/matched.csv)

| 窗口出现增量 | 首批突增 | 首批普通 | 复测突增 | 复测普通 |
|---|---:|---:|---:|---:|
| 任一所采中断或软中断 | 20/56 | 16/56 | 29/58 | 18/58 |
| HVS | 15/56 | 10/56 | 24/58 | 13/58 |

合并后有 49/114 个突增窗口出现计数变化，普通窗口为 34/114。**仍有 65 个突增窗口没有相应增量。** 来宾快照所围窗口的中位长度约 1.2 ms，长于典型突增。跨段的窗口可能重叠，同一作业内的段也相关。以上差异只描述关联。

### 宿主机

[Windows 采集器](../scripts/mixed_host.ps1)以普通权限读取 Hyper-V Virtual Processor 的调度等待原值、调度计数基数、来宾运行、监控程序运行、迁移及中断。仅限能识别单个来宾实例的本机，保留 VP 编号，不保存虚拟机标识。采集程序在 Windows 本地临时目录运行，不改执行策略。虚拟处理器 VP 编号与宿主物理核心编号不能互换。

- **映射**　逐个在 8 个来宾 CPU 上运行 400 ms 单线程负载。每次同编号 VP 的来宾运行占比都最高，范围 88.69%～97.83%，见[核对表](../evidence/mixed-irq/mapping.csv)。映射只对本次会话有效。
- **对时**　通过 Windows 互操作管道请求 GetSystemTimePreciseAsFileTime，来宾在请求前后读 UTC。每批 25 个往返，取最后 10 ms 内完整往返给出的偏移交集。按作业前后两组偏移上下界的外包范围，再向外各加 0.5 ms 及读时钟边缘。106 组校准中偏移下界最低 −6.574 ms，上界最高 39.038 ms，单组区间最宽 0.512 ms。每次求解还用相邻单调时钟读数夹住 UTC 锚点，检查作业与顺序。没有证据排除两次校准之间的突发时钟跳变。[校准原始值](../evidence/mixed-irq/sync.csv) · [区间](../evidence/mixed-irq/clock.csv)
- **时间分辨率**　[微软使用说明](https://learn.microsoft.com/en-us/windows/win32/perfctrs/about-performance-counters)明确提示，性能计数器按每秒至多一次的采集频率设计。本轮 5 ms 查询只用于探查可见性。[质量表](../evidence/mixed-irq/quality.csv)显示 32,935 次查询的间隔中位数 5.037 ms、查询耗时中位数 1.811 ms。8 个 VP 的相邻读数中，2,898 处基数重复，16,228 处来宾运行增量超过基数增量，87 处等待增加而调度次数未变。重复基数处向外扩窗。保留原值和异常，不把短窗比值当作精确的运行占比。另给出[至少一秒的趋势汇总](../evidence/mixed-irq/trend.csv)，它沿用同一采集流。
- **判读**　原版 watch 两批突增和普通组的宿主窗口中位长度约 11.61～11.92 ms，全部有调度增量。分组累计来宾计数增量与基数增量之比，首批约 86.31% 与 87.61%，复测约 86.28% 与 89.37%。窗口两端各加 5 ms 后仍同向，见[窗口敏感性](../evidence/mixed-irq/sensitivity.csv)。每次调度对应的等待原值增量两批方向不同。一个窗口常覆盖整次求解及其前后活动。该记录不能把一次调度、迁移或一次中断定位到某个计算段，不能相加换算暂停时间。

## 3　采样开销和正式性能

两批诊断始终开启 Windows 采集，按同批同内核 off 的推进中位数计增幅。off 保留诊断程序的关闭分支，thin 做稀疏的线程计时、切换和用户态周期及指令采样，watch 再加 CPU 30 观测。每批每版每档 192 次。[采集计划](../scripts/mixed_irq_run.py) · [计时明细](../evidence/mixed-irq/overhead.csv)

| 来宾采样增量 | 原版首批 | 原版复测 | 新版首批 | 新版复测 |
|---|---:|---:|---:|---:|
| thin | +9.33% | +10.40% | +18.24% | +9.55% |
| watch | +9.23% | +10.07% | +16.90% | +12.50% |

推进区间不含准备和清理。原版 watch 的两项开销中位数分别为首批 901、893 µs 和复测 874、895 µs。单次短算例全程开销仍大，只建议用专门的诊断作业。两档的微小反向差值在测量波动范围内。

为单独观察 Windows 采集的影响，另用没有编入线程采样的原版做[开关对照](../scripts/mixed_host_cost.py)。8 个配对区组平衡先后顺序，每组每状态 2 个独立 MPI 作业，每作业 12 次。记录宿主 CSV 在每个作业期间的写入增量。开启采集后中位数 1.646 → 1.719 ms，变化 +4.47%，配对区组重采样 95% 区间 [−6.12%, +13.82%]。P90 变化 −3.89%，区间 [−28.12%, +41.85%]。8 组有 4 组更快，无法给出稳定的宿主开销估计。**不可将这组测量与上表的百分比直接相加。** [原始作业](../evidence/mixed-irq/cost/jobs.csv) · [统计](../evidence/mixed-irq/host-cost.csv)

### 只用无采样作业判断优化效果

- 基准使用 [mixed_hybrid_bench](../tools/mixed_hybrid_bench.cpp) 的 plain 路径，无线程采样编译宏、无中断观测线程、无 Windows 采集器。每批 60 个独立 MPI 作业，每作业 12 次，每版 4 次。每 3 次各含一种内核，每版在每个位置出现次数相等。预热 8 步后重新分发相同初值，取各进程 96 步推进墙钟的最大值，排除启动、分发、回收和数值核对。P90 按 $0.9(n-1)$ 线性插值，配对作业整体重采样 2,000 次，不剔除慢轮。
- [direct-wide](mixed-cpu.md) 只让独立行内点使用 AVX2。新选项 `--exchange direct-tuned --poll-rows 16` 在[进程分区切口](../src/mixed_hybrid.cpp)收到 halo 后也用该行核。对水平物理边用 [wall_row<true,true>](../src/wall_sweep.hpp) 分离角点与中段，恒温整行可直接复制，其余中段沿用已有 compact 算术。时间层互不重叠，行首不必对齐。原有边界贡献、角点优先级、每 16 行轮询和步末屏障不变。GCC x86-64 下按 AVX2 能力选择，求解器不支持时回退，基准程序拒绝给回退路径标注加速。
- 两批起始条件不同，比较限定在批内。[无采样计时和置信区间](../evidence/mixed-irq/performance.csv) · [首批](../evidence/mixed-irq/first/records.csv) · [复测](../evidence/mixed-irq/repeat/records.csv)

| 每版每批 240 次 | 首批中位数 / ms | 首批 P90 / ms | 复测中位数 / ms | 复测 P90 / ms |
|---|---:|---:|---:|---:|
| direct | 1.695 | 2.564 | 1.999 | 2.942 |
| direct-wide | 1.223 | 1.788 | 1.395 | 2.046 |
| direct-tuned | 1.178 | 1.622 | 1.295 | 1.965 |

| direct-tuned 对照对象 | 中位数变化与 95% 区间 | P90 变化与 95% 区间 | 作业内中位数胜次 |
|---|---|---|---:|
| 首批 direct | −30.53% [−35.06%, −26.49%] | −36.75% [−41.11%, −31.58%] | 60/60 |
| 复测 direct | −35.22% [−40.40%, −26.42%] | −33.20% [−40.51%, −23.99%] | 59/60 |
| 首批 direct-wide | −3.68% [−9.08%, +1.48%] | −9.31% [−14.81%, −1.57%] | 43/60 |
| 复测 direct-wide | −7.17% [−11.63%, −0.12%] | −3.98% [−15.78%, +8.73%] | 42/60 |

原版到新版本的增益包含上一轮的独立行优化。本轮叠加了切口行和水平边两项改动，未分别量化贡献。未更改默认选择。

## 4　数值验收与复现

[验证日志](../evidence/mixed-irq/validation.log) · [热量表](../evidence/mixed-irq/heat.csv) · [双层与子域测试](../tests/mixed_parallel.cpp) · [每步热量核算](../tests/mixed_progress_heat.cpp) · [离线校验](../tests/mixed_irq_records.py)

1. 正式计时前验算三版解析解、旋转与热量收支。解析解误差表与串行存档逐字节相同，旋转对照最大误差约 3.55×10⁻¹⁵。原绑定下每轴 256 和 1024 区间、DRNR 与 RNDR 各跑 96 步，三版共 1,152 个热量步。目标算例还从同一初值分别推进到 1～96 步，核对末两层。目标最大单步、累计热量残差约 7.29×10⁻¹⁶、9.71×10⁻¹⁶。
2. 热收支以新旧层能量差加旧层净外流乘时间步核验。考虑边角权重、恒温边反力及跨分区通量。6 种进程线程组合、14 种实现、81 种边型和额外轮询间隔，共 161,328 对双层场最大差 0。50,400 步全域最大单步、累计残差约 5.14×10⁻¹⁵、2.39×10⁻¹⁴。4,242 个非空名义子域最大残差约 3.09×10⁻¹⁵。验收要求双层场差 ≤10⁻¹²，单步和子域残差 <10⁻¹²，累计 <10⁻¹¹。
3. 两批性能 1,440 次、宿主开关 384 次、稀疏诊断 2,304 次和扰动校验 8 次均核对第 95、96 步，差为 0。Release 严格构建全套 160/160，干净提交重建混合边界 57/57，SIMD Release 与 ASan + UBSan Debug 各过 7 项定向测试。未做多节点或 ThreadSanitizer 验证。
4. [实测环境](../evidence/mixed-irq/profile/environment.txt)为 Ryzen 9 8945HX、WSL2 Ubuntu 24.04、Linux 6.18.33.2、GCC 13.3 和 Open MPI 4.1.6。原始 CPU 按 rank 和线程顺序为 0、2、4、6、8、10、12、14。启动前筛查 0.4 s，目标 CPU 平均忙占比 ≤5%、单核 ≤25%，MPI 关闭自动绑核，由程序校验。DRNR 依次为左恒温、右对流、下法向梯度、上对流，物性与初值见[基准算例](../tools/mixed_cases.hpp)。HEAT2D_SIMD 对应早期 SIMD 实验，本轮在该选项关闭时仍可用局部 AVX2 路径。

### 从干净源码复核

在仓库根目录使用 Bash、CMake、Ninja、GCC、Open MPI、OpenMP 和 Python 3.10 以上版本。离线回放无需 Windows 或 perf 权限。绘图使用 Matplotlib 和中文字体，按环境调整 Python 路径。实测从 da5318d 导出重建，两个计时程序的 SHA256 与实测版本分别一致。离线单元测试比对 14 张 CSV（含宿主开关对照）。下面独立复核 13 张主分析表及图像。跨机器时字体与 Matplotlib 版本可能影响图片字节，数值优先按误差门槛判断。

```bash
set -e
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 5
ctest --test-dir "$b" -R '^mixed_' --no-tests=error --output-on-failure -j 12
python3 -B tests/mixed_irq_records.py -v
d=evidence/mixed-irq
out="$b/irq-replay"
python3 -B scripts/mixed_irq_report.py "$d" "$out"
for t in clock mapping checks controls spikes events overhead matched performance pairs quality trend sensitivity; do
  cmp "$d/$t.csv" "$out/$t.csv"
done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_irq_plot.py "$out" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
echo "Matched 13 CSVs and figure"
```

### 在同样的 WSL2 与 Windows 环境重新采集

接前面的 Bash 会话。要求原始拓扑与 CPU 30 可用、AVX2、单一来宾实例、Windows PowerShell 7 命令 pwsh.exe、可用的 WSL 互操作与 Hyper-V VP 计数器、Linux 线程 perf 事件权限以及 HVS、HYP 等计数。不要并行启动其他重负载。采样期间避免挂起系统。若映射、时钟或数据完整性检查失败，保留异常记录并在新目录重测。不要更改权限或用零值替代缺失数据。

```bash
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=ACTIVE OMP_PROC_BIND=FALSE
for mode in direct direct-wide direct-tuned; do
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" --poll-rows 16 verify > "$b/eigen-$mode.csv"
  cmp evidence/mixed/convergence.csv "$b/eigen-$mode.csv"
  mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$mode" --cpus 0 2 4 6 8 10 12 14 > "$b/heat-$mode.csv"
  cmp evidence/mixed-irq/heat.csv "$b/heat-$mode.csv"
  OMP_WAIT_POLICY=PASSIVE python3 -B tests/mixed_rotation.py "$b" --exchange "$mode" --poll-rows 16 > "$b/rot-$mode.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$b/rot-$mode.csv"
  echo "Matched heat, rotation, eigen $mode"
done

dst=$(mktemp -d "$b/irq.XXXXXX")
python3 -B scripts/mixed_irq_run.py "$b" "$dst" first repeat
python3 -B scripts/mixed_host_run.py "$b" "$dst" --interval 5
python3 -B scripts/mixed_host_cost.py "$dst" --build "$b"
python3 -B scripts/mixed_irq_report.py "$dst" "$dst"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_irq_plot.py "$dst" "$dst/comparison.png"
echo "$dst"
```

如只需检查跨系统入口，可在另一个新目录给 mixed_host_run.py 和 mixed_irq_report.py 同时加 `--pilot`，仅采集校准与阳性校验。首轮试采暴露出两侧时钟有偏移，故正式作业增加前后校准。另一次独立试跑因对照 CPU 繁忙无法确认全部映射，程序拒绝使用该组数据。随后在逐核校验前也加入空闲检查，复验通过。上述试跑均不进入报告。采集时使用 gzip，存档将 host.csv 和两批 slices.csv 无损改为 xz，已核对解压字节，每份只保留一种格式。

**下一步**　若有可用的宿主事件追踪，先通过可控负载验证它是否包含同一 VP 的停跑与恢复时刻，再与更精细的来宾中断入口和出口对齐。若只有聚合计数，保留未定分类，在原生 Linux 上复测相同段长与采样率。[后续五版对照](mixed-factor.md)已分别测量切口行、水平边界和两者交互的影响。
