# 等待怎样沿相邻 MPI 进程传播？

**H75～H76 · 2026-12-27 · 实现 d333487**　固定每轴 256 个区间、DRNR、96 步、4 个 MPI 进程 × 每进程 2 个 OpenMP 线程，保持 [原始绑定](mixed-pin.md)和 direct 的每 16 行轮询策略。用同一单调时钟追踪每一步，按每 8 步汇总。两批原版最慢的诊断样本中，**88.33% 和 89.90% 的接收等待区间与相邻进程尚未进入同一步的区间重合**。这些比例按各进程等待的总和计算，不能当成总推进时间的加速上限。

把上下物理边界的角点和中段分开计算，能缩短 rank 3 工作线程的计算时间。独立关闭追踪后，推进中位数降低 0.36%，P90 升高 5.22%。**保留原版，优化版只供显式对照。**

![两轮推进耗时与真实诊断中相邻进程的等待传播](../evidence/mixed-wave/comparison.png)

## 一次真实的三跳等待

[复测作业 45 第 4 次求解](../evidence/mixed-wave/example.csv)属于原版的诊断慢组，没有注入延迟。图中以 rank 0 主线程进入第 71 步为 0。回看[逐步记录](../evidence/mixed-wave/repeat/steps.csv.gz)，第 70 步 rank 0 工作线程比主线程早 15.341 µs 到达步末屏障，记录到退出的时刻却晚了 172.304 µs。第 71 步工作线程从 172.325 µs 开始，到 186.331 µs 到达下一道屏障。该步它只计算了约 14 µs。主线程在 43.032 µs 就到达屏障，直到 186.924 µs 才离开，186.974 µs 开始第 72 步。

| 接收进程 | 等待的时间步 | 等接收开始 / µs | 接收完成返回 / µs | 距 rank 0 进入第 72 步还有 / µs |
|---|---:|---:|---:|---:|
| rank 1 | 72 | 66.677 | 189.489 | 120.297 |
| rank 2 | 73 | 105.324 | 200.124 | 81.650 |
| rank 3 | 74 | 149.303 | 206.922 | 37.671 |

rank 1 要先收到 rank 0 第 72 步所需的旧层，才能完成切口行并投递第 73 步。rank 2 的第 73 步同理制约 rank 3 的第 74 步。三个接收方在同一个起点前都已开始等候。表中最后一列是三个重叠区间，不能相加。屏障前后读时钟也可能包含线程未被调度的时间。当前证据可定位到屏障退出时刻的差异，无法进一步断定原因是 OpenMP 运行库、来宾调度还是宿主机抢占。

## 测量定义与对照

1. **时钟对齐。** [基准程序](../tools/mixed_hybrid_bench.cpp)检查 4 个进程属于同一共享内存域且 Linux 时间命名空间设备号与 inode 相同。逐步记录用 `CLOCK_MONOTONIC` 整数纳秒，汇集后所有进程统一减去本次求解最早的线程开始时间。参见 [Linux 时间命名空间](https://man7.org/linux/man-pages/man7/time_namespaces.7.html)和 [Open MPI 4.1.6 计时源码](https://github.com/open-mpi/ompi/blob/v4.1.6/ompi/mpi/c/wtime.c#L75-L82)。`MPI_Wtime` 只用来计算各个进程内部的持续时间。未跨节点比较时钟。
2. **每步记录。** [求解器](../src/mixed_hybrid.cpp)按线程预分配[轨迹](../include/heat2d/mixed_hybrid.hpp)。主线程记录进入本步、投递结束、等接收前后、切口计算结束、等发送返回、到达与离开屏障，工作线程记录进入本步及到达、离开屏障。`test_ns` 是该步检测接收的累计用时，在独立计算阶段中扣除。等接收和等发送使用两组 [MPI_Waitall](https://www.mpi-forum.org/docs/mpi-4.1/mpi41-report/node76.htm)，返回时只能确认该组完成，无法识别每条消息实际抵达的时刻。无逐步 MPI 汇总或文件写入。每次常规和诊断求解都从相同的初温场开始。
3. **保守识别。** 对于进程 B 的第 $s$ 步，从真实邻居中选主线程最晚进入该步的 A。若 $L=begin(A,s)-ready(B,s)$ 至少为 1 µs，B 进入收消息等待时，A 尚未开始这一步，因而该消息尚未投递。计入 $L$，两个邻居同时晚到也只计一次。该区间是测得的等待区间中能确认邻居尚未开始的部分。可能有调度间隙，不能将它全部解释成有效 MPI 调用时间。剩余区间包括投递、进展、调用与调度等开销。
4. **连续传播。** 沿同一方向继续检查，只有 C 的第 $s+1$ 步也比原始的 $begin(A,s)$ 至少早 1 µs 进入接收等待，才计两跳。第三跳同理检查 D 的第 $s+2$ 步。后续等待如果只发生在 A 开始之后，就不算在这条链上。三跳是两跳的子集，同一链的不同起点也可能分别计数。用[回放脚本](../scripts/mixed_wave_report.py)的 `links` 和 `sensitivity` 核对。
5. **人工扰动。** [单独链接的 PMPI 测试](../tests/mixed_wave_delay.cpp)只在预热 8 步、诊断先行、单个 direct 算例下使用。在第 24 步的 rank 0 和第 64 步的 rank 3 等发送返回后各忙等约 120 µs，让下一次投递延后。初次[试跑](../evidence/mixed-wave/control/preflight.csv)中，第一处延迟遇到另一端也晚到，正向链只检出第一跳，反向链检出三跳。随后[四个独立校验作业](../evidence/mixed-wave/control/pulses.csv)共八次扰动均检出三跳。测试数据单独存放，未混入正式计时。该例能检查时间对齐和方向，不能说明自然波动都来自同一原因。

## 波动集中在哪一段

每种实现每轮 96 次诊断，分别取耗时最低 48 次和最高 10 次。每行给出组内中位数，末列单独按组内总和相除。等待取 4 个主线程均值，步末同步取 8 个线程均值。各项都先对每线程的 96 步求和。所有指标来自同次诊断。

| 原版 direct | 推进 / ms | 接收等待 / ms | 步末同步 / ms | 每次至少两跳的起点数 | 等待中邻居未开始的比例 |
|---|---:|---:|---:|---:|---:|
| 首轮快组 | 1.630 | 0.151 | 0.360 | 3 | 54.16% |
| 首轮慢组 | 3.243 | 1.013 | 1.123 | 40.5 | 88.33% |
| 复测快组 | 1.674 | 0.162 | 0.373 | 4 | 53.17% |
| 复测慢组 | 3.458 | 1.109 | 1.172 | 51.5 | 89.90% |

- **没有固定的慢步段。** 分别看各时间窗在 10 次慢组诊断中的中位数。[首轮](../evidence/mixed-wave/first/windows.csv)最长的是第 57～64 步，369.37 µs。[复测](../evidence/mixed-wave/repeat/windows.csv)最长的是第 1～8 步，254.39 µs。窗长度按所有线程最晚退出屏障的时刻之差计算，首窗从最早进入第一步起算。跨窗的传播由完整轨迹判定，按起点归属窗口。常规最慢 10 次和诊断最慢 10 次在两轮都只重合 5 次。
- **上游自身也可能在等待。** 在原版全部诊断的晚到区间里，有 39.61%、38.12% 与发送方上一步等接收的区间重合，另有 18.70%、15.23% 与其上一步主线程已到屏障但工作线程尚未到达的区间重合。每条接收记录只与发送方这两段不相交的区间求交。不同接收记录仍可能对应相同物理时段。不能把这些比例当成互相独立的根因。
- **传播方向会变。** 原版两轮各有 85、99 个三跳起点，覆盖 43、45 次求解。0→1→2→3 分别为 32、60 次，反向分别为 53、39 次。将阈值提高到 5 µs，仍有 78、88 个三跳起点。详见[首轮方向](../evidence/mixed-wave/first/links.csv)、[复测方向](../evidence/mixed-wave/repeat/links.csv)及两张[首轮](../evidence/mixed-wave/first/sensitivity.csv)与[复测](../evidence/mixed-wave/repeat/sensitivity.csv)阈值表。

## 优化实验与实际结果

[上一轮](mixed-pin.md)发现 rank 3 线程 1 在快组经常计算最久。它拥有上壁 Robin 行。基于这一线索，实验版 [row_compact](../src/mixed_step.hpp) 把上下物理行分成角点与非角点。角点沿用[原逻辑](../src/wall_sweep.hpp)，固定壁复制投影值，中段在循环外选择外法向梯度、零换热或对流公式。保持原来的浮点次序，先乘时间步系数再乘 Biot 数。GCC 向量化报告确认该中段生成了 16 字节向量循环，项目手工 SIMD 选项保持关闭。内部行、每线程实际行数、接收轮询、双缓冲和屏障不变。`direct-compact` 是 direct 加上 `compact_walls=true` 的工具别名，仍只由主线程更新进程切口。

| 批次 | 每版常规次数 | 原版 → 优化版中位数 / ms | 原版 → 优化版 P90 / ms | 作业中位数胜次 |
|---|---:|---:|---:|---:|
| [首轮](../evidence/mixed-wave/first/summary.csv) | 96 | 1.680 → 1.673 (−0.42%) | 2.719 → 2.513 (−7.58%) | 24/48 |
| [复测](../evidence/mixed-wave/repeat/summary.csv) | 96 | 1.956 → 1.747 (−10.67%) | 2.796 → 2.811 (+0.54%) | 24/48 |
| [全程不追踪](../evidence/mixed-wave/plain/summary.csv) | 256 | 1.894 → 1.887 (−0.36%) | 2.816 → 2.963 (+5.22%) | 26/64 |

- **局部收益。** 按两批诊断的所有求解取中位数，rank 3 工作线程的累计计算用时从 1.183、1.177 ms 降到 0.960、0.943 ms。rank 0 主线程从 1.139、1.137 ms 降到 1.088、1.080 ms。复测慢组的接收等待（先对进程取平均，再对求解取中位数）却从 1.109 升到 1.130 ms，同步从 1.172 升到 1.178 ms。边缘更早算完，也可能提前开始等其他进程。详见[首轮分组](../evidence/mixed-wave/first/groups.csv)和[复测分组](../evidence/mixed-wave/repeat/groups.csv)。
- **追踪干扰。** 单独运行的诊断相对本版常规推进的中位数变化，首轮原版 +8.04%、优化版 +19.94%，复测原版 −2.06%、优化版 +7.17%。这个差值包含独立求解的波动，不能把负值解释为采样加速。性能比较仅用无追踪时间，最后一批整个作业从未运行诊断。该批中位数和 P90 相对变化的整作业 Bootstrap 95% 区间分别为 −4.49% 至 +7.44%、−5.31% 至 +13.28%，不支持稳定获益。
- **计时方法。** [启动脚本](../scripts/mixed_wave_run.py)固定 CPU 0、2、4、6、8、10、12、14，按进程、线程顺序绑定并检查，禁止 OpenMP 动态缩减，等待策略 ACTIVE。每个作业前测 0.4 s，要求目标 CPU 平均忙占比 ≤5%、单核 ≤25%。首轮和复测共 96 个独立作业，按 ABBA 或 BAAB 比较原版 A 与优化版 B，每四个作业交叉平衡实现顺序与诊断先后。另 64 个独立作业只做常规计时，顺序 ABBA BAAB 或取反。每次预热 8 步，从同一初温重置，常规取进程推进墙钟最大值，排除分发、回收和独立核验。P90 按 $0.9(n-1)$ 线性插值。用配对作业为单位有放回重采样 2000 次，保留作业内的相关性，未删慢样本。
- **设置。** [环境记录](../evidence/mixed-wave/first/environment.txt)为 Ryzen 9 8945HX、WSL2 Ubuntu 24.04、G++ 13.3、Open MPI 4.1.6、Release C++17，`-O3 -DNDEBUG -ffp-contract=off`。单位正方形，257×257 节点，扩散率与导热系数均为 1，时间步长 $1/(8N^2)$。初温 $20+40\sin(\pi x)\sin(\pi y)$。左壁恒温 20，右壁对流系数 2、环境 0，下壁外法向梯度 4，上壁对流系数 2、环境 10。参见[参数定义](../tools/mixed_cases.hpp)。

## 正确性与复现

[验证日志](../evidence/mixed-wave/validation.log) · [热量表](../evidence/mixed-wave/heat.csv) · [C++ 回归](../tests/mixed_parallel.cpp) · [离线测试](../tests/mixed_wave_records.py)

- 串行解析解表逐字节相符。四种进程和线程组合的旋转误差最大 3.55×10⁻¹⁵。两版在原始绑定下另做[逐步收支](../tests/mixed_progress_heat.cpp)，每版检查 256、1024 区间和 DRNR、RNDR 各 96 步，合计 768 步，双层场最大差 0。目标 DRNR 最大单步和累计残差约 7.29×10⁻¹⁶、9.71×10⁻¹⁶。热量用新旧层能量差加旧层净外流乘时间步，含角点权重和恒温反力。逐步回收不用于性能计时。
- 六种进程线程组合、11 种实现选项、81 种边型，含轮询间隔扩展，共 126,696 对双层场最大差 0。39,600 个全域热量步单步和累计最大残差约 5.14×10⁻¹⁵、2.39×10⁻¹⁴，3333 个非空名义子域最大残差 3.09×10⁻¹⁵。验收标准为双层差 ≤10⁻¹²，单步和子域残差 <10⁻¹²，累计 <10⁻¹¹。额外检查强对流数值范围、进程间参数不一致、空线程、轨迹清空及屏障先后。
- 正式 160 个作业，896 次常规、384 次诊断分别核对第 95 和 96 步，最大差为 0。人工扰动不计入此数。图中的片段从复测原版可展示起点中选取，优先最长链和诊断慢组，再选首跳差值最接近该组中位数的例子。切勿用诊断时间线给同作业另一条常规记录逐步归因。
- 严格 Release 全部 151 项通过。用 `git archive d333487` 在独立目录重建，48 项混合边界测试通过，15 张表和对照图逐字节复现。启用 SIMD 的 Release、启用 ASan 和 UBSan 的 Debug 各通过 5 项定向测试，另运行了两种采样模式。未检查跨节点传播，未用 ThreadSanitizer。

在 Ubuntu 24.04 的项目根目录用 Bash 运行。构建需要 CMake、Ninja、C++17、OpenMP、MPI 和 Python ≥3.10。回放只读已保存的 CSV 和 gzip 记录。绘图另需 Matplotlib 和中文字体，跨环境可能有字节差异。

```bash
set -e
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 4
ctest --test-dir "$b" -R '^mixed_' --output-on-failure --no-tests=error -j 12
python3 -B tests/mixed_wave_records.py -v
d=evidence/mixed-wave
out="$b/replay-wave"
python3 -B scripts/mixed_wave_report.py "$d" "$out"
for p in first repeat; do
  for t in summary solves windows groups links sensitivity; do
    cmp "$d/$p/$t.csv" "$out/$p/$t.csv"
  done
done
for f in example.csv control/pulses.csv plain/summary.csv; do cmp "$d/$f" "$out/$f"; done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_wave_plot.py "$out" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
echo "Matched 15 CSVs and figure"
```

以下是原机器的数值检查与计时。确认 `lscpu -e=CPU,CORE` 列出的 CPU 可用且分属不同核心。为确保可比，采集脚本固定了本机的八个编号。更换 CPU 集合需另建数据并对应修改脚本，避免覆盖原存档。

```bash
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=ACTIVE
for m in direct direct-compact; do
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$m" --poll-rows 16 verify > "$b/$m.csv"
  cmp evidence/mixed/convergence.csv "$b/$m.csv"
  mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$m" --cpus 0 2 4 6 8 10 12 14 > "$b/heat-$m.csv"
  cmp evidence/mixed-wave/heat.csv "$b/heat-$m.csv"
done
dst=$(mktemp -d "$b/wave.XXXXXX")
for phase in control first repeat plain; do
  opts=()
  if [[ "$phase" != first ]]; then opts=("--$phase"); fi
  python3 -B scripts/mixed_wave_run.py "$b" "$dst/$phase" "${opts[@]}"
done
python3 -B scripts/mixed_wave_report.py "$dst" "$dst"
if [[ -f "$dst/example.csv" ]]; then
  OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_wave_plot.py "$dst" "$dst/comparison.png"
fi
```

后续[双线程同步实验](mixed-barrier.md)已分开统计到达差、到齐后的共同等待和退出差，并在原绑定下做了两批全程关闭诊断的独立复验。
