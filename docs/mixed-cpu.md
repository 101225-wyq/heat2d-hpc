# 独立行计算突然变慢时，线程在做什么？

**H79～H80 · 2026-12-27 · 实现 b2280c6**　固定 DRNR、每轴 256 区间、96 步、4 个 MPI 进程各 2 个 OpenMP 线程。采用原始 direct、每 16 行轮询、原始 CPU 绑定和 OpenMP 步末屏障。不叠加 [direct-pair](mixed-barrier.md) 或 [direct-compact](mixed-wave.md)。

**结论**　原版两批完整采样的 93,991 个独立计算段里，492 段达到突增门槛。其中仅 8 段能由 WSL 内可见的线程切出解释过半额外耗时。另有 476 段的线程 CPU 记账明显增加，用户态指令数几乎不变，用户态周期增长不足以按常态速率解释时间差。现有证据不支持把大多数突增归因于来宾线程抢占或计算内核多做了工作。Windows 宿主机是否暂停了虚拟 CPU 仍待验证。

通过缩短正常计算段减少总耗时。新选项 `direct-wide` 只改变独立行内点的计算，使用互不重叠的缓冲区和 256 位自动向量化。无采样时两批中位耗时分别降低 **28.71% 和 32.67%**，P90 分别降低 **30.99% 和 25.93%**。保留原版作为基准，优化版显式启用。

![独立行突增、采样开销与无采样优化对照](../evidence/mixed-cpu/comparison.png)

## 1　怎样区分线程切出和计算时间增加

在[上一轮](mixed-barrier.md)里，相邻进程首次连续三跳等待前常见某个线程步内耗时变长。本轮直接测量单次连续算行的区间。主线程每次进入 MPI_Test 前结束当前段，返回后另开一段。工作线程每步只计算一个独立区间。仅统计这些区间，不把投递、检测、等接收、切口计算、等发送或步末等待混入其中。本次分段没有与上一轮的三跳事件逐条对应。

[独立采样程序](../tools/mixed_cpu_bench.cpp)为每线程预留缓冲区。读取计数器、时钟和执行行循环的顺序见 [observe](../tools/mixed_cpu_probe.hpp)。每次推进后才回收记录。采样只编入 mixed_cpu_bench，正式性能用 mixed_hybrid_bench 单独测量。

1. **时间域。** 读取用户态周期与指令，记录外侧墙钟 $t_0$、线程 CPU 时钟 $c_0$、内侧墙钟 $t_1$，执行独立行循环。结束时依次读取 $t_2,c_1,t_3$，再读用户态周期和指令。墙钟为 CLOCK_MONOTONIC，计量段长 $W=t_2-t_1$。线程 CPU 时间 $C=c_1-c_0$ 的计量区间更宽，按 $M=(t_1-t_0)+(t_3-t_2)$ 扣除两侧全部时间后再判断增长。原始 $C$ 可以大于 $W$。
2. **调度证据。** 每个线程独立打开 [PERF_RECORD_SWITCH](https://man7.org/linux/man-pages/man2/perf_event_open.2.html)，使用同一单调时钟和事件时间戳。将切出到切入的区间与 $[t_1,t_2)$ 求交得 $D$。只有交集计入，单独报告抢占标志。[读环形缓冲区](../tools/mixed_switch.hpp)时拒绝溢出、时间倒序、未知记录和未配对事件。未采集的 off、wall 两级在 schedule 表中记 0，不可理解为期间没有切换。
3. **硬件证据。** perf 分组读取用户态 cycles 和 instructions，排除内核和 hypervisor。要求两个计数均为正且 running 和 enabled 增量相等，不能用未获得计数的时间推算执行进度。实测 [ranges.csv](../evidence/mixed-cpu/ranges.csv) 中对应硬件采样的计数均有效。计数区间略宽于行循环，包含读时钟的用户态部分。用同一批、同一内核、采样级别、进程、线程、局部行起止位置的中位数作参照。主线程可能提前停止轮询，行数必须匹配。
4. **判别规则。** 记各量的组内参照为 $W_0,C_0,P_0$，其中 $P$ 表示用户态周期。额外耗时 $E=W-W_0$ 至少 20 µs 且 $W$ 至少为 $2W_0$ 时计一次突增。若 $D$ 覆盖至少一半 $E$，归入来宾切出。没有切出重叠且 $C-M-C_0$ 覆盖至少一半 $E$ 时，再检查周期增量是否达到 $0.5E P_0/W_0$。达到者称为 CPU 时间与周期同增，未达到者记录为时间与周期不匹配。其余归为未定。缺硬件计数时不做周期判定。这些规则只描述观测特征，不能测出频率或证明根因。

Linux 的 [线程 CPU 时钟](https://github.com/torvalds/linux/blob/v6.18/kernel/time/posix-cpu-timers.c#L191-L200)依据[调度器运行记账](https://github.com/torvalds/linux/blob/v6.18/kernel/sched/core.c#L5485-L5524)。[中断和虚拟化时间处理](https://github.com/torvalds/linux/blob/v6.18/kernel/sched/core.c#L794-L822)依赖内核与虚拟化环境。CPU 记账、排除内核后的硬件事件和墙钟测的是不同范围。仅凭这三个量仍无法分开宿主调度、来宾中断、频率变化与虚拟计数器行为。

## 2　哪些证据支持判别

| 完整采样，合并两批 | 原版 direct | direct-wide |
|---|---:|---:|
| 测到的行区间 | 93,991 | 93,993 |
| 突增 | 492（0.523%） | 332（0.353%） |
| 切出覆盖过半额外耗时 | 8 | 6 |
| CPU 时间与周期同增 | 2 | 3 |
| CPU 时间增、周期增幅不足 | 476 | 318 |
| 未定 | 6 | 5 |

- 原版 476 段中，墙钟、线程 CPU 时间和用户态周期相对各自匹配中位数的倍数，分别取中位数为 6.78、5.47、1.17。全部 476 段的指令数都在参照值的 1% 内。该特征同时出现在主线程 280 段、工作线程 196 段。没有证据将它归结为单个线程角色。
- [逐段记录](../evidence/mixed-cpu/events.csv)里，首轮作业 37 第 1 次，rank 3 主线程第 11 步局部行 [17,32) 的墙钟从参照 4.469 µs 到 99.067 µs。线程记账 103.967 µs，采样边缘共 8.967 µs。周期 9,661 → 23,088，指令 40,397 → 40,398，未见来宾切出。对照首轮作业 17 第 1 次，rank 2 主线程第 90 步相同行区间耗时 93.106 µs，其中 58.070 µs 与一次非自愿切出重叠。两段墙钟接近，调度证据不同。
- [阈值复核](../evidence/mixed-cpu/spikes.csv)中，原版完整采样将 20 µs 改为 10 和 50 µs 后，周期增幅不足的段分别为 579/607、101/112。每 8 步采样在 11,635 段中检出 65 次突增，65 次均出现同一特征。只记录墙钟时，原版 95,400 段有 515 次突增。分段样本在同一求解中相关，不能当成独立作业。记录同时重叠的时间也不能相加估计总加速比。
- [独立校验作业](../evidence/mixed-cpu/controls.csv)在 rank 0 工作线程第 24 步增加 300,000 次无符号整数迭代，在 rank 3 主线程第 64 步首段请求睡眠 150 µs。两版各 4 次，8 次额外工作均检出 CPU 和周期同增，8 次睡眠均检出切出，重叠约 262～314 µs。睡眠测试验证切换可见性，未模拟宿主机暂停。校验记录不进入自然突增和性能统计。

## 3　采样本身花了多少时间

[采集顺序](../scripts/mixed_cpu_run.py)将两种内核和五种采样级别组成 10 种情况，每批 40 个独立 MPI 作业，每作业 10 次求解。每 10 个作业，各情况在每个位置出现一次，任意两种不同情况按给定先后顺序相邻一次。稀疏采样的起始相位覆盖 0～7，每批每个相位 5 次。两个线程在同一步采样。每次先预热 8 步，重置双缓冲再计时。

| [推进中位数相对同版 off 的变化](../evidence/mixed-cpu/overhead.csv) | direct 首轮 | direct 复测 | direct-wide 首轮 | direct-wide 复测 |
|---|---:|---:|---:|---:|
| wall，只读两次墙钟 | +6.52% | +18.46% | +14.14% | −6.06% |
| cpu，增加线程时钟、边缘时钟和切换事件 | +39.96% | +39.99% | +83.37% | +53.32% |
| all，再增加用户态周期和指令 | +113.47% | +106.37% | +199.97% | +132.10% |
| sparse，每 8 步完整采样一次 | +11.12% | +13.92% | +24.67% | +7.80% |

时间取进程最大推进耗时。诊断的 off 仍会走一次关闭分支，用作评估采样影响的对照。负值包含批次内波动，不说明读时钟能加速。每线程打开计数器和结束时读取调度事件都在推进区间之外。原版完整采样两批的准备中位数约 170、170 µs，结束清理中位数约 197、224 µs。首次打开设备可能更久，详见[首轮原始计时](../evidence/mixed-cpu/profile/records.csv)与[复测](../evidence/mixed-cpu/replica/records.csv)。日常定位建议先用 sparse，对短时间段再用 all。不能将各项增幅相减当成单个系统调用的成本。

## 4　针对性优化与无采样对照

针对独立行循环的实际指令成本，缩短每次正常计算的占用时间。未改动系统调度参数。[独立段选择](../src/mixed_hybrid.cpp)只在主线程轮询之间的行块和工作线程的独立行调用 [independent_interior](../src/wall_sweep.hpp)。原有 MPI 切口和四条物理边界更新保持不变。

- 不同时间层分别使用独立的存储区，在单次行调用中可用 `__restrict__` 说明输入输出不重叠。只对这个函数请求 GCC x86-64 的 AVX2 与 256 位优先宽度，保留浮点加法顺序并关闭乘加收缩。每行 257 点中有 255 个内点，允许未对齐访问和尾部处理。CPU 或编译器不支持时，求解器回退到原版，基准程序拒绝给回退结果标注加速。
- 检查本机二进制，原版 `update_row` 使用 128 位，优化内点循环有 YMM 的 vmovupd、vaddpd、vsubpd 和 vmulpd。与上次 bda8605 干净构建比较，原版行更新和边界函数去掉地址后的指令序列一致，外围循环存在少量分支和寄存器差异。以 rank 1 主线程首段 [1,17) 为例，首轮完整采样中位指令数从 43,046 降到 20,967，用户周期从约 10,121 降到 6,232，段内墙钟从 4.694 µs 降到 2.725 µs。实验联合改变了别名约束和向量宽度，不能分配各自的收益。
- 性能对照的可执行文件没有编入独立段采样。每批 64 个独立作业，每个作业按 ABBA BAAB 或 BAAB ABBA 的顺序，各 4 次。A 为 direct、B 为 direct-wide。每次推进时间取各进程墙钟最大值，不含分发、回收、数值核验或作业启动。P90 在 $0.9(n-1)$ 位置线性插值。按配对作业整体重采样 2000 次，保留作业内相关性，不筛除慢轮。

| 每版 256 次 | 原版 → 优化版中位数 / ms | 相对变化及 95% 区间 | 原版 → 优化版 P90 / ms | 相对变化及 95% 区间 | 作业内中位数胜次 |
|---|---:|---|---:|---|---:|
| [首轮](../evidence/mixed-cpu/first/summary.csv) | 2.362 → 1.684 | −28.71% [−32.05%, −23.48%] | 3.589 → 2.477 | −30.99% [−39.69%, −25.89%] | 62/64 |
| [复测](../evidence/mixed-cpu/repeat/summary.csv) | 2.342 → 1.577 | −32.67% [−37.76%, −28.02%] | 3.289 → 2.436 | −25.93% [−31.13%, −19.22%] | 60/64 |

仅建议在本次验证的同类机器和工作负载下试用。即便某个核心的独立区间更短，也不能据此推断宿主机暂停的发生率下降。

## 5　正确性与复现

[验证日志](../evidence/mixed-cpu/validation.log) · [热量表](../evidence/mixed-cpu/heat.csv) · [串并行回归](../tests/mixed_parallel.cpp) · [采样与离线校验](../tests/mixed_cpu_records.py)

- 先核对解析解表、旋转误差和热量收支，再性能计时。两版解析解误差表逐字节等于串行存档，旋转对照最大误差约 3.55×10⁻¹⁵。原绑定下每轴 256、1024 区间，DRNR、RNDR 各跑 96 步，两版共 768 个热量步，目标 DRNR 最大单步与累计残差约 7.29×10⁻¹⁶、9.71×10⁻¹⁶。热量按新旧能量差加旧层净外流乘时间步，含边角权重和恒温边反力。目标算例另验从初值连续跑 1～96 步各自的最后两层。
- 6 种进程与线程组合、13 种实现选项、81 种边型和额外轮询间隔，共 149,784 对双层场对照最大差 0。46,800 步全域热量最大单步和累计残差约 5.14×10⁻¹⁵、2.39×10⁻¹⁴，3,939 个非空名义子域最大残差约 3.09×10⁻¹⁵。双层差上限 10⁻¹²，单步和子域残差 <10⁻¹²，累计 <10⁻¹¹。
- 1,024 次无采样推进、800 次诊断对照和 8 次人工扰动均核对第 95、96 步，差值为 0。严格构建全套 157 项通过。SIMD Release 与 ASan + UBSan Debug 各过 5 项定向测试，另验时间线、无采样及五档诊断。未做宿主机调度跟踪、跨节点测试或 ThreadSanitizer。
- [环境](../evidence/mixed-cpu/first/environment.txt)为 Ryzen 9 8945HX、WSL2 Ubuntu 24.04、Linux 6.18.33.2、G++ 13.3、Open MPI 4.1.6。按 rank 和线程顺序固定 CPU 0、2、4、6、8、10、12、14。MPI 关闭自动绑核，程序核对线程掩码和实际 CPU。启动前筛查 0.4 s，目标 CPU 平均忙占比 ≤5%、单核 ≤25%。物性、初温、时间步长和边界与[上一轮同一算例](mixed-wave.md)一致。项目的 HEAT2D_SIMD 和 HEAT2D_COUNTERS 选项关闭，它们分别控制早期 SIMD 和硬件计数器实验。本次仅为新入口启用局部的 ISA 选择和 Linux 采样。

### 从仓库根目录复核存档

Linux 上使用 CMake、Ninja、GCC、Open MPI、OpenMP 和 Python 3.10 以上版本。离线分析无需 perf 权限。绘图使用 Matplotlib 和中文字体，按本地环境调整 Python 路径。从实现提交导出干净源码重建，54 项混合边界测试通过，两个计时程序与实测版本的 SHA256 各自相同，8 张 CSV 和对照图逐字节复现。跨机器应按数值误差验收，字体和绘图库版本也会影响图片字节。

```bash
set -e
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 5
ctest --test-dir "$b" -R '^mixed_' --no-tests=error --output-on-failure -j 12
python3 -B tests/mixed_cpu_records.py -v
d=evidence/mixed-cpu
out="$b/cpu-replay"
python3 -B scripts/mixed_cpu_report.py "$d" "$out"
for t in first/summary repeat/summary overhead spikes ranges events controls schedule;do
  cmp "$d/$t.csv" "$out/$t.csv"
done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_cpu_plot.py "$out" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
echo "Matched 8 CSVs and figure"
```

### 重新测量

接上面的 Bash 会话。需要本机同样的 CPU 编号及拓扑、GCC x86-64 与 AVX2。采样另需 Linux 允许当前用户通过 perf_event_open 获取线程切换事件和用户态硬件计数。若不具备条件，保留无采样对照并离线验证已有记录。本次未更改系统权限。命令先复验数值，再启动两批独立计时和三组诊断作业，结果放在新临时目录中。

```bash
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=ACTIVE
for mode in direct direct-wide; do
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" --poll-rows 16 verify > "$b/eigen-$mode.csv"
  cmp evidence/mixed/convergence.csv "$b/eigen-$mode.csv"
  mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$mode" --cpus 0 2 4 6 8 10 12 14 > "$b/heat-$mode.csv"
  cmp "$d/heat.csv" "$b/heat-$mode.csv"
  OMP_WAIT_POLICY=PASSIVE python3 -B tests/mixed_rotation.py "$b" --exchange "$mode" --poll-rows 16 > "$b/rot-$mode.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$b/rot-$mode.csv"
done

dst=$(mktemp -d "$b/cpu.XXXXXX")
for phase in first repeat; do
  python3 -B scripts/mixed_wave_run.py "$b" "$dst/$phase" --wide --plain
done
for phase in control profile replica; do
  python3 -B scripts/mixed_cpu_run.py "$b" "$dst/$phase" "$phase"
done
python3 -B scripts/mixed_cpu_report.py "$dst" "$dst"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_cpu_plot.py "$dst" "$dst/comparison.png"
echo "$dst"
```

采集时流式写入 `slices.csv.gz`，归档采用更小的 `slices.csv.xz`。三个目录解压后的内容均逐字节一致，每个目录仅保留其中一种格式供分析。使用[验证日志](../evidence/mixed-cpu/validation.log)中的解压后 SHA256 核对原始数据。

**后续验证**　[稀疏采样与 Hyper-V 计数](mixed-irq.md)对照了独立行、来宾中断与宿主窗口。现有计数的时间分辨率不足以判定单次虚拟处理器暂停。
