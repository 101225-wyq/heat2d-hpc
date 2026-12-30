# 四步分块能否减少两步推进的长尾

**2026-12-26 · H37、H38**　本文记录 V3.3。当前 `--schedule adaptive` 使用 [V3.4](hybrid-rounds.md)，`--schedule adaptive-v3.3` 复测本页分工，`--schedule adaptive-v3.2` 保留[原两步策略](hybrid-stability.md)，未指定调度时仍用 `baseline`。本次只改大工作集的 64～191 步分支。以 2048² 内点、96 步、4 个 MPI 进程、每进程 2 个 OpenMP 线程为重点。

**结论**　同轮比较中，四步提前交换减少了交界阶段的等待，三个网格的 P90 都下降。用旧提交和新版分别编译、关闭轨迹记录后，三种绑核布局的 P90 仍下降 9.05%～13.95%，但相对 MAD 均上升。可以说这台机器上的慢轮耗时下降了，整体波动仍需优化。

![独立编译后的单轮耗时分布和两阶段屏障等待](../evidence/hybrid-tail/tail.png)

左图每个小点是一次完整推进，竖线为该行的 P90。右图是独立诊断作业的累计屏障时间，两个阶段分别取中位数，不含探测和最后的单步。左图的 Front 表示 CPU 布局。右图的 Front 8 表示八步提前交换，两者互相独立。

## 先看独立编译的结果

[同一份驱动](../tools/tail_snapshot.cpp)分别包含 A 的 `53f616b` 原始头文件和 B 的 `4097b4b` 新头文件。两份程序都直接调用 `Schedule::adaptive`，不记录决策轨迹，MPI 屏障后计推进的最大进程用时。编译前核对其他共享核心源码一致。每种位置做 4 对作业，顺序为 AB、BA、BA、AB。每个作业独立预热一次，测 8 轮。因此下表按每版本 32 次计算分位数，没有把两个独立进程作业中的第 i 轮当作同时测量。

| WSL 布局 | V3.2 → V3.3 中位 ms | P90 ms | P90 降幅 | MAD / 中位数 | 最大值 ms |
|---|---:|---:|---:|---:|---:|
| [spread](../evidence/hybrid-tail/snapshot/summary.csv) | 107.75 → 106.58 | 144.30 → 131.24 | 9.05% | 5.13% → 20.04% | 170.82 → 134.04 |
| [front](../evidence/hybrid-tail/snapshot-front/summary.csv) | 109.54 → 98.54 | 146.87 → 126.38 | 13.95% | 10.02% → 18.91% | 177.62 → 134.66 |
| [back](../evidence/hybrid-tail/snapshot-back/summary.csv) | 108.86 → 90.63 | 146.37 → 126.86 | 13.33% | 11.33% → 13.63% | 172.25 → 128.35 |

所有布局仍有快慢轮。例如 [spread 原始记录](../evidence/hybrid-tail/snapshot/raw/timings.csv)中，旧版 32 轮没有低于 90 ms 的数据，12 轮高于 120 ms。新版有 14 轮低于 90 ms，另有 13 轮高于 120 ms。P10 从 102.16 降至 78.65 ms，比 P90 降得更多，因而中间八成样本的跨度从 42.14 增至 52.59 ms。90 和 120 ms 是描述分布的取值，未用于剔除样本。注意新旧版各自最慢的轮数很少，32 轮不足以可靠推断 P99。

spread 先测，观察到两簇用时后才增加 front、back。所有位置使用同一套预算和分行规则。各布局的 `environment.txt` 有头文件、驱动和库的 Git 对象编号，`raw/load.csv` 记录真实 CPU 集合和启动条件。没有改变 Windows 电源计划，也没有测量宿主的逐轮频率、内存控制器或虚拟 CPU 调度。跨时段的绝对差值不能单独归因于绑核或温度。

## 从缓存复用到线程同步

### 1. 固定行内核，单独改变时间分块

[单线程实验](pair-reuse.md)用 2048×256 内点、16 步、相同 `update_row`，每种深度 8 次硬件计数和一次 Cachegrind 模拟。下列计数按内点更新数归一化。

| 连续推进深度 | 硬件 cache-misses / 千点 | 模拟 1 MiB 缓存数据未命中 / 千点 | cycles / 点 |
|---|---:|---:|---:|
| 1 | 16.029 | 251.228 | 2.527 |
| 2 | 8.992 | 126.101 | 2.651 |
| 4 | 4.890 | 63.051 | 2.513 |
| 8 | 3.088 | 31.526 | 2.417 |

行内存跨度约 16 KiB，三行已超过本机 32 KiB L1 数据缓存。把后续时间层尽早推进可以缩短行的复用距离，模拟结果主要在更大的缓存中变化。硬件通用事件、模拟数据未命中、实际 DRAM 字节数的口径不同。这里没有进程交换与线程竞争，深度 2 的每点周期还略高于深度 1。选择深度时继续看实际并行作业。

### 2. 只增加深度会把等待移到交界处

[第一组实验](../evidence/hybrid-tail/summary.csv)每配置 6 批共 48 轮。`blend` 是 V3.2，`early` 在第一阶段就交换中间层，`tile4` 和 `tile8` 在内部连续推进更多步，余下交换留给交界阶段。重点网格上相对 V3.2，三者的配对节时率分别为 3.51%、19.16%、23.31%，P90 分别上升 0.38%、下降 20.78%、下降 28.26%。

[诊断](../evidence/hybrid-tail/profile.csv)中，V3.2 到 tile8 的每线程分块屏障由 92 次降至 24 次，主线程内部计算后累计等待却从 9.24 增至 24.29 ms，工作线程补算交界后的等待从 20.27 增至 26.80 ms。主线程算完内部行时还要等较重的工作线程，随后工作线程又要等主线程补足交换。[追加四批](../evidence/hybrid-tail/confirm-effects.csv)里 tile8 在 2048² 上的 P90 仍下降 11.89%，在 1921×1537、95 步、2×4 上却上升 12.07%。因此又测了把每块全部 MPI 交换提前的两种深度。

### 3. 对照四步和八步提前交换

[第二组实验](../evidence/hybrid-tail/front-summary.csv)对比 `blend`、`tile8`、`front4`、`front8`。重新编译后同一程序内对照，独立于上一组。V3.3 选用 `front4`。下表为各配置 4 批、每模式共 32 轮的结果。

| 内点、步数 | P×T | V3.2 → V3.3 中位 ms | P90 ms | 配对节时率 | 胜出 | 相对 MAD |
|---|---|---:|---:|---:|---:|---:|
| 2048²、96 | 4×2 | 113.23 → 83.84 | 147.17 → 131.33 | 20.91% | 27/32 | 10.50% → 5.76% |
| 2305×1907、69 | 4×2 | 85.47 → 65.23 | 114.46 → 94.50 | 25.50% | 27/32 | 12.07% → 7.68% |
| 1921×1537、95 | 2×4 | 62.92 → 54.85 | 91.40 → 60.18 | 13.22% | 31/32 | 4.70% → 3.30% |

[逐批结果](../evidence/hybrid-tail/front-batch.csv)里 12 个配置批次的 P90 全部下降，耗时中位数下降 11 次。2048² 的 P90 与中位数之差仍从 33.94 增至 47.49 ms。`front8` 在两个大网格降低 P90 更多，但在 2048² 和 1921×1537 的相对 MAD 高于旧版。`front4` 在三个网格的同轮对照里同时改善了 P90 和相对 MAD，且比 `front8` 的单次最长屏障等待更短，因而优先采用。数据支持在这三个网格继续使用和复测这一策略，其他机器的最优深度可能不同。

[分阶段诊断](../evidence/hybrid-tail/front-profile.csv)每个配置、每个模式共 8 次。在 2048² 上，工作线程在补算交界后累计等待从 14.92 降至 0.18 ms，在内部区间完成后累计等待从 6.24 升至 15.10 ms。含探测的工作线程总等待从 22.27 降至 17.21 ms，主线程总等待从 8.58 降至 2.12 ms。MPI 调用本身从 18.77 变成 19.35 ms。改善来自重新安排可重叠的工作和减少同步。各线程计算及等待时间会重叠，各列分别求中位数，不能相加当作求解时间。2305×1907 的工作线程总等待还从 30.26 升到了 35.70 ms，单次等待和完整求解的长尾也要分开看。

## 如何在两层数组上安全地连续推进四步

[分支选择](../src/adaptive_policy.hpp)保留 V3.2 的工作集条件。内点 nx、ny，P 个进程、每进程 T 个线程，取 `W = 16 × (nx+2) × ceil(ceil(ny/P)/T)` 字节。P、T 均大于 1，最少进程行数至少 4T，W > 4 MiB 且 64 ≤ 步数 < 192 时才进入此路径。前 4 步继续用于估计本地负担，真正推进场量。其余情况保留原调度规则。

[run_blocks 与 adapt](../src/mpi_hybrid.hpp)使用以下约束。

1. **先确定所有进程都能用的深度**　设 `q = floor(floor(ny/P)/T)`。扣除主线程可能移出的最大行数和两行保留量后，要求 `q − floor(q/8) − 2 ≥ 2(D−1)+1`。四步需要 q ≥ 10，实验中的八步需要 q ≥ 19。判定只使用各进程共有的分区信息。实际移交行数仍可因进程而异。行数不足时回到较浅的分块，深度 2 用提前交换。余数按 4、2、1 步依次处理，单步用原 `overlap`。96 步实际执行 4 步探测加 23 个四步块。
2. **内部行形成波前**　块开始时 A 是当前层，B 是上一层。线程区间为 `[lo, hi)`，第 k+1 层内部行范围缩至 `[lo+k, hi−k)`。写完 B[j]，便可用相邻三行计算 A[j−1]，随后类似地计算 B[j−2]、A[j−3]。这些行写回前，旧值在上一个时间层的最后一次邻行读取已经结束。区间边缘缺的行留到屏障后补算。
3. **提前交换**　主线程把所分配的 D 行放到进程末端，其余行留在首端。每步在两个进程边缘分别算 D、D−1、…、1 行，形成两块逐层缩小的三角区域。新边界行所需的上一步邻行已在更宽的一层完成，因而线程 0 可在第一阶段依次完成 D 次常规 halo 交换。其他线程从自己区间内部推进，不访问传入的幽灵行。仍由初始化 MPI 的线程调用 MPI，调用次序和每步通信量不变。
4. **同步后补交界**　屏障后，每个线程负责一个右侧交界 h，逐层补算 `[h−k, h+k)`，k 从 1 到 D−1。最宽时两相邻交界区域仍留有间隔，读取邻行时不会遇到另一线程同时覆盖同层。整个补算阶段结束再同步一次。每线程每块两道显式屏障，未把线程组进出时的隐式同步算进去。偶数步后 A 保存当前层，B 保存前一层，无需额外全场副本。
5. **改变需求时**　先看 `tile_depth`、`local_probe`，再看 `adapt` 的尾步处理和 `run_blocks` 的行范围。若把五点格式改为更宽的模板，须重新推导各层缩减量、MPI 幽灵行宽度和交界区安全距离。仅改深度常数不足以保证正确性。

## 证据和复现

### 实验口径

- WSL2 Ubuntu 24.04，Ryzen 9 8945HX，Windows 平衡模式，GCC 13.3、Open MPI 4.1.6、C++17，Release 使用 `-O3 -DNDEBUG -ffp-contract=off`。性能数据关闭项目显式 SIMD。另做启用项目 SIMD 选项的构建回归，混合行内核仍用原公式。未在多节点上验证。
- [启动控制](../scripts/stability_run.py)沿用 0.5 秒空闲窗口，所选 CPU 平均忙碌率 ≤5%，最高 ≤25%，无换页。每个可见核心取一个逻辑 CPU，`taskset` 与显式 `OMP_PLACES` 逐线程核对，`OMP_PROC_BIND=close`、`OMP_DYNAMIC=false`、`GOMP_SPINCOUNT=300000`。本机 spread 使用 2、6、10、14、18、22、26、30 的前缀，front 取 0 至 14 的偶数，back 取 16 至 30 的偶数。运行中的负载只记录，不事后筛选。
- [四模式驱动](../tools/hybrid_adaptive.cpp)在同一作业内交错轮换、反转次序。各模式预热一次，每批正式测 8 轮。计时包含真实的 4 步探测、分行、推进和轨迹写入，取进程墙钟最大值。重置场、收集两层、串行对照、读取进程资源和最终归约在计时外。诊断每批 4 轮，独立于正式数据。时钟包含屏障调用及返回开销，无法区分自旋、线程休眠或宿主抢占。
- [报告脚本](../scripts/tail_report.py)检查试验次序、进程数、两层误差、探测移交量、MPI 最大时间、更新行数和分阶段时钟。配对节时率是同轮 `1 − 新耗时 / 旧耗时` 的中位数。P90 降幅用各自的 P90 计算，分位数线性插值。MAD 是到中位数的绝对偏差的中位数，相对 MAD 再除以中位数。分阶段等待先对工作线程取均值，再对进程取均值、对各次诊断取中位数。`max_barrier_ms` 则按次取所有线程、所有进程的最大单次屏障时间，再跨次取中位数。
- H37 使用 `12f1a33` 的 [main](../evidence/hybrid-tail/main) 和 [confirm](../evidence/hybrid-tail/confirm) 数据，均使用相同的二进制文件。H38 的 [front](../evidence/hybrid-tail/front) 目录记录新一组提前交换对照，仍绑定 spread。该程序显式选择四个候选，选定 front4 后再更新 CLI 别名并用独立程序复核。不同批次和构建的结果分别计算，比较时只使用同组基准。

### 数值验收

[双层日志](../evidence/hybrid-tail/fields.log)记录 11 种布局的 2,514 次调度检查、4 种布局的 4,822 次分块检查，当前层、前一层相对串行的最大差均为 0。[新增测试](../tests/wave_fields.cpp)覆盖极窄行、非均匀分区、最大移交、零块、连续调用、临界深度和 64、65、66、191 步。N=1024、2×2、95 步的正弦算例实际触发四步分块，另用离散特征值 `g = 1 − 8r sin²(π/(2N))` 独立计算第 94、95 步的全场 `g^k u₀`。两次最大差均约 1.22×10⁻¹⁵。

[10 份收敛表](../evidence/hybrid-tail/convergence.log)逐字节匹配[串行解析基准](../evidence/convergence.csv)，N=128 末阶 2.00016。4 MiB 两侧的 N=1023、1024 脉冲输出也匹配。小网格收敛表检验离散精度，大网格双层与正弦检验覆盖新调度路径。[验证记录](../evidence/hybrid-tail/validation.log)包括 2,080 次混合计时和诊断求解、36 次单线程检查，双层最大差均为 0。6 个自适应入口与独立 Python 公式共比对 54 次，最大差 9.72×10⁻¹⁵ 以内，并拒绝全部 6 次不稳定步长。Release 72/72，开启 SIMD 的构建 103/103，Debug 混合专项 46/46。干净副本 9/9 项专项通过，14 张表和图逐字节复现。ASan/UBSan 检查时关闭了 MPI 泄漏检测，没有运行 ThreadSanitizer。

### 只回放存档

在 Heat2D 根目录使用 Python 3.12。出图使用含 Matplotlib 的环境。数值回放不要求硬件计数器或 Git 历史。

```bash
set -eo pipefail
data=evidence/hybrid-tail
out=build-hybrid/tail-replay
mkdir -p "$out"
python3 -B scripts/pair_reuse.py report "$data/reuse"
python3 -B scripts/tail_report.py "$data" "$out"
for f in snapshot snapshot-front snapshot-back; do
  python3 -B scripts/tail_snapshot.py "$data/$f" > "$out/$f.csv"
  cmp "$out/$f.csv" "$data/$f/summary.csv"
done
for f in "$data"/*.csv; do cmp "$f" "$out/$(basename "$f")"; done
~/.venvs/science/bin/python -B scripts/tail_plot.py "$data" "$out/tail.png"
python3 -B tests/tail_records.py -v
```

### 新建构建并复测

> `tail_snapshot.py --build` 的历史对照需要原开发历史。当前快照可直接回放存档，详见[复现范围](evidence.md#snapshot-scope)。

原始独立编译实验的 B 版为 `36a160a`。如需复测本页性能，在该版本的独立工作树执行，当前版本的 `adaptive` 已加入反馈。

```bash
set -eo pipefail
cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build build-hybrid -j 6
ctest --test-dir build-hybrid --no-tests=error --output-on-failure
export OMP_DYNAMIC=false OMP_WAIT_POLICY=PASSIVE
for t in 1 2 4 8; do
  for p in 1 2 3 4; do
    if ((p*t<=8)); then mpirun --bind-to none -n "$p" build-hybrid/adaptive_fields "$t"; fi
  done
done
for pt in '2 2' '2 3' '3 2' '2 4'; do
  read -r p t <<<"$pt"
  mpirun --bind-to none -n "$p" build-hybrid/wave_fields "$t"
done
for mode in adaptive-v3.3 adaptive-v3.2; do
  for p in 1 2 3 4 8; do
    mpirun --bind-to none -n "$p" build-hybrid/heat2d_hybrid --threads "$((8/p))" \
      --schedule "$mode" verify | cmp - evidence/convergence.csv
  done
done
for n in 1023 1024; do
  build-hybrid/heat2d_solve pulse "$n" 65 1e-7 > build-hybrid/check-serial.csv
  mpirun --bind-to none -n 2 build-hybrid/heat2d_hybrid --threads 2 \
    --schedule adaptive-v3.3 pulse "$n" 65 1e-7 | cmp - build-hybrid/check-serial.csv
done
```

在单独目录把 SIMD 切为 ON 做第二套 Release 回归。Debug 配置与[消毒器命令](hybrid-budget.md)相同。性能采集需要具备 16 个可见核心、`taskset`、`/proc/pressure/cpu` 和 `getrusage` 的 Linux。独立编译的对照需要本地 Git 历史含 `53f616b`，前后版本共用的核心源码应一致。先结束其他编译和测试。单线程 PMU 与 Cachegrind 的重采命令见[缓存实验](pair-reuse.md)。

```bash
set -eo pipefail
trial=$(mktemp -d build-hybrid/tail.XXXXXX)
power='Windows Balanced'
python3 -B scripts/tail_run.py build-hybrid "$trial/main" --power "$power"
python3 -B scripts/tail_run.py build-hybrid "$trial/confirm" --power "$power" --confirm
python3 -B scripts/tail_run.py build-hybrid "$trial/front" --power "$power" --front
python3 -B scripts/tail_report.py "$trial" "$trial"
for layout in spread front back; do
  folder=snapshot
  if [[ "$layout" != spread ]]; then folder="snapshot-$layout"; fi
  python3 -B scripts/tail_snapshot.py "$trial/$folder" --build build-hybrid \
    --layout "$layout" --power "$power" > "$trial/$folder.csv"
  cp "$trial/$folder.csv" "$trial/$folder/summary.csv"
done
~/.venvs/science/bin/python -B scripts/tail_plot.py "$trial" "$trial/tail.png"
```

电源字符串只写入记录。上面用当前代码重跑全部模式，追溯 H37 原始编译版本可在 `12f1a33` 的独立工作树运行当时的 main 和 confirm。存档回放在相同绘图库、字体版本下可逐字节比对图。更换环境后优先核对数据表。
