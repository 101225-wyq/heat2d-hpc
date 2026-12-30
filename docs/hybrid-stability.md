# 2048²、96 步的混合调度复测

**2026-12-26 · H35、H36**　默认仍为 `baseline`。当前 `--schedule adaptive` 使用 [V3.4](hybrid-rounds.md)，`--schedule adaptive-v3.3` 复测 [V3.3](hybrid-tail.md)，`--schedule adaptive-v3.2` 可复测本页 V3.2，`--schedule adaptive-v3.1` 可逐项复测[此前的短算例策略](hybrid-budget.md)。本轮只改变大工作集的 64～191 步分支。重点算例为 2048×2048 内点、4 个 MPI 进程、每进程 2 个 OpenMP 线程、96 步。它在上轮对 V2 胜负各半，本轮直接以 V3.1 为对照。

**在这台机器上建议启用 V3.2 的理由**　10 个批次的中位耗时都下降，同轮 71/80 次更快，主实验和追加复测的 P90 都下降。收益主要来自同一线程连续计算相邻两层的内部行。分行修正收窄了探测结果的波动，对耗时的额外帮助较小。主实验的相对离散度仍上升，不能据此承诺每次都更快。

![每批对照、候选策略及额外网格结果](../evidence/hybrid-stability/wave.png)

## 先用相同计算路径估计波动

[旧记录与新筛选](../evidence/hybrid-stability/jitter.csv)中 `combined` 直接执行固定方案。历史标签 `adaptive` 指 V3，它在本算例也走同一个固定内核，另有分支判断和轨迹写入。对这两列计算每轮 `abs(T_combined / T_V3 − 1)` 的中位数，再合并两列算相对 MAD，即绝对中位偏差除以中位数。前者反映同轮差距，后者反映整组离散。二者之和最小的布局进入后续测试，同分时取合并中位耗时较小者。筛选不使用 V3.2 的成绩。

| WSL 布局 | 同内核同轮差距 | 合并相对 MAD | V3.1 中位数 ms | V3.1 P90 ms | V3.1 相对 MAD |
|---|---:|---:|---:|---:|---:|
| H34 历史 | 12.25% | 7.96% | 164.66 | 186.48 | 9.41% |
| front | 5.41% | 4.05% | 136.53 | 152.56 | 4.00% |
| back | 7.25% | 5.86% | 139.85 | 142.63 | 3.37% |
| spread | 4.24% | 5.14% | 135.67 | 159.33 | 3.47% |

三种布局各 4 次启动、各模式 32 轮。spread 的综合分与 front 很接近，back 的 V3.1 P90 反而更低。历史数据来自不同时段，环境、编译结果与启动条件都可能变化。表中跨时段差异不能用于计算代码加速比。前期一次试采中途重新编译，整次废弃并从头采集。归档三阶段的 `binary.txt` 相同，含 inode、文件大小和修改时间。选定策略后再将 CLI 的 `adaptive` 指向被测的 `blend`，重新构建验证。性能实验始终使用显式模式名。

### 负载控制和计时边界

- Ubuntu 24.04 / WSL2，Ryzen 9 8945HX，WSL 可见 16 核 32 逻辑 CPU。Windows 电源计划保持 Balanced。GCC 13.3、Open MPI 4.1.6、C++17、Release、`-O3 -DNDEBUG -ffp-contract=off`，关闭项目显式 SIMD。实际编译命令在各目录的环境记录中。
- [采集器](../scripts/stability_run.py)每次 MPI 启动前采样 0.5 s。所选 CPU 的平均忙碌率不超过 5%，单核不超过 25%，期间无换页才启动。连续 60 次未找到空闲窗口就停下，保留未完成记录。用 `taskset`、显式 `OMP_PLACES`、`OMP_PROC_BIND=close`、`OMP_DYNAMIC=false`、`GOMP_SPINCOUNT=300000`、`mpirun --bind-to none`。spread 在本机按 2、6、10、14、18、22、26、30 依次取 P×T 个逻辑 CPU，每核一个线程。实际分配见各批 `load.csv`。
- 正式主实验和追加实验中，启动前所选 CPU 平均忙碌率最高分别为 3.13% 和 1.00%，运行期间其余 CPU 平均忙碌率最高 3.75% 和 4.52%，CPU pressure 的 some 时间占比最高 0.66% 和 0.59%。没有观测到 swap 活动。上述数据是整次启动的 WSL 视角，不能排除 Windows 宿主抢占、频率变化、缓存和内存带宽争用。
- [测试驱动](../tools/hybrid_adaptive.cpp)在同一 MPI 作业内预热各模式一次，再以轮换和反向顺序各测 8 轮。[批次顺序](../scripts/wave_run.py)另对算例轮换、反向。每轮复原相同初值，屏障后计完整推进，取最慢进程的墙钟时间，包含探测、选择和轨迹写入。初始化、收集、串行核验与 [getrusage](../tools/solve_usage.hpp) 采样放在计时外。完整保存慢轮。两个诊断批次各 4 轮，只用于解释分项。归档的两份诊断 `environment.txt` 沿用 8 轮的计时模板，实际轮数以 `timings.csv` 和驱动循环为准，已修正后续采集时的文字说明。
- 对每轮计算 `1 − T_候选/T_对照`，取中位数作为配对节时率。表中耗时为各自的中位数，二者之比会给出不同的节时率。P90 用排序后线性插值。`lower_batches` 对比各批两个耗时中位数，批内配对节时率为正是另一个统计量。进程数和线程数不算重复样本。

## 优化前后与拆分试验

[主实验逐轮记录](../evidence/hybrid-stability/paired)包含 768 次正式推进和 128 次独立诊断。[追加实验](../evidence/hybrid-stability/confirm)包含 512 次正式推进，保留重点网格并换入三个此前未参与主实验的矩形。两个阶段分别汇总，所有百分数以 V3.1 为对照。

| 阶段 | 内点、步数 | P×T | V3.1 → V3.2 中位 ms | 配对节时率 | 更快轮数 | 中位数更低的批次 |
|---|---|---|---:|---:|---:|---:|
| 主 | 2048² × 96 | 4×2 | 138.87 → 109.72 | 20.25% | 43/48 | 6/6 |
| 主 | 1571×1453 × 96 | 4×2 | 50.62 → 49.99 | 5.85% | 32/48 | 4/6 |
| 主 | 2017×1763 × 97 | 2×4 | 103.63 → 85.87 | 18.23% | 41/48 | 6/6 |
| 主 | 1901×1549 × 79 | 3×2 | 84.45 → 70.84 | 14.93% | 42/48 | 5/6 |
| 追加 | 2048² × 96 | 4×2 | 142.73 → 113.08 | 18.03% | 28/32 | 4/4 |
| 追加 | 1637×1379 × 87 | 4×2 | 43.01 → 41.04 | 7.61% | 25/32 | 3/4 |
| 追加 | 1919×1667 × 103 | 2×4 | 89.21 → 80.32 | 14.80% | 27/32 | 4/4 |
| 追加 | 2305×1907 × 69 | 4×2 | 103.36 → 83.00 | 19.01% | 28/32 | 4/4 |

重点算例的主实验 P90 从 167.16 降至 150.93 ms，相对 MAD 从 5.86% 升至 7.99%。追加实验 P90 从 166.99 降至 144.71 ms，相对 MAD 从 11.25% 降至 10.72%。比较两列耗时中位数，节时率分别为 20.99% 和 20.77%。2305×1907 的 P90 从 116.92 增至 117.41 ms，退步 0.42%。1571×1453 有一批按中位耗时计算退步 12.13%。短算例仍需要本机复测。

可核算[主实验统计](../evidence/hybrid-stability/summary.csv)、[两两对照](../evidence/hybrid-stability/effects.csv)、[逐批中位数](../evidence/hybrid-stability/batch.csv)以及[追加统计](../evidence/hybrid-stability/confirm-summary.csv)、[追加对照](../evidence/hybrid-stability/confirm-effects.csv)、[追加逐批结果](../evidence/hybrid-stability/confirm-batch.csv)。

### 为什么有些批次会慢

1. **环境和批次**　主实验第 2B 批四种模式的中位耗时同时升高。V3.1 从相邻 2A 的 133.03 变为 169.19 ms，V3.2 从 115.26 变为 137.63 ms。两次作业期间其他 CPU 的平均忙碌率分别为 3.45% 和 3.75%。看起来有共同扰动，仅凭这两个数难以定位。
2. **探测噪声与等待**　V3.1 在 48×4 个进程决策中有 21 次零移交、94 次取到上限。V3.2 两项都为 0，同轮进程间移交行数极差的中位数由 17.5 收窄到 9。极差与总耗时的 Spearman 相关系数仅为 −0.049 和 −0.146。最大进程探测 MPI 时间与总耗时的相关系数为 0.345、0.532，非自愿上下文切换次数对应 0.236、−0.047。各组 major fault 为 0。探测本身计入总耗时，MPI 调用也可能等待较晚到达的进程。相关性不足以单独归因。
3. **计算与同步**　以 `lite` 为 V3.1，单独收缩移交量 `damped` 配对节时 1.66%，27/48 轮更快。仅做两步分块 `wave` 为 18.39%，41/48 轮更快。两者组合 `blend` 为 20.25%。`blend` 比 `wave` 的增量为 2.67%，仅 25/48 轮更快。采用组合是为了保留重点算例的正向结果并限制极端分行。分行修正在部分其他网格有负收益。
4. [分项诊断](../evidence/hybrid-stability/profile.csv)先算进程均值，再取 8 次诊断的中位数。V3.1 → V3.2 的主线程计算由 101.64 降至 83.42 ms，工作线程计算由 107.69 降至 91.37 ms，MPI 调用由 30.02 降至 28.65 ms，工作线程末端等待由 22.89 增至 27.92 ms。两步分块把较多工作移到第一阶段，第二阶段等待可能增加。这些时钟互相重叠，不能加总为墙钟时间。计算时间下降符合缩短数据复用距离的预期。本轮未读取 DRAM 或缓存硬件计数器，尚不能量化带宽收益。

## V3.2 的改动与正确性依据

[预算规则](../src/adaptive_policy.hpp)用所有进程都能算出的最大双层分块估计值 `16 × (nx + 2) × ceil(ceil(ny / P) / T)` 字节。仅当它大于 4 MiB、64 ≤ 步数 < 192、P 和 T 都大于 1 且最少进程行数 ≥ 4T 时启用本改动。4 MiB 是实测分段参数。其余情况沿用 V3.1。P 和 T 在启动时固定。

[adapt 与 run_blocks](../src/mpi_hybrid.hpp)先真实推进 4 步，用主线程 MPI 及计算时间、最慢工作线程计算时间估算移交量。对本进程 n 行，令 `q = ceil(n/T)`，先按 V3.1 算 `d₀ = min(proposal, floor(q/8))`，再取 `floor((d₀ + floor(q/16) + 1)/2)`。2048² 的 q=256，将可能的 0～32 行收缩到 8～24 行。这个经验规则会让测得零负担的进程也移出一些行，解释了为何需要单独测试该改动。进程各自分行，选择不新增集体通信。

对余下步数，每两步共用原来的 A、B 两层数组。离散公式、时间步长、每步的边界交换及稳定性限制 `rx + ry ≤ 1/2` 均保持原样。

1. 线程 0 交换 A 的边界并写 B 的两条进程边界行。各线程按自己的内部区间 `[lo, hi)` 写 B。写完 B[j] 后，若 `j ≥ lo + 2`，立即用 B 的三行写回 A[j−1]。所有依赖旧 A[j−1] 的三条 B 行都位于该线程的区间内且已完成。
2. 屏障后，线程 0 交换 B 的边界并更新 A 的进程边界行。各线程补算自己区间的首尾行，此时邻区的 B 已就绪。空区间跳过，单行只更新一次。再次同步后 A 是当前层，B 是前一层。
3. 每对步不需要交换指针或复制全场。若剩一个奇数步，沿用一次常规 `overlap` 推进和指针交换。线程始终留出 MPI 边界，跨区读取只发生在所需数据准备好后。

### 独立验证

- [双层日志](../evidence/hybrid-stability/fields.log)中 [adaptive_fields](../tests/adaptive_fields.cpp) 覆盖 11 种布局共 2,514 次检查。[wave_fields](../tests/wave_fields.cpp) 另做 728 次，覆盖 2×2、2×3、3×2、2×4，含窄网格、不等分区、极端分行、单双步尾部和统计开关。与串行两层的最大绝对差均为 0。布局有重叠。
- 384 次筛选、768 次主计时、128 次诊断、512 次追加计时均核对当前和上一时间层，最大绝对差均为 0。额外用 N=1023/1024、2×2、65 步的脉冲算例核对 4 MiB 门槛两侧，完整输出与串行逐字节相同。
- [解析收敛比对](../evidence/hybrid-stability/convergence.log)中 V3.1、V3.2 各 5 份表与[串行表](../evidence/convergence.csv)逐字节相同。正弦解 N=128 误差 5.68705×10⁻⁶，时间步随网格间距平方缩小，末阶 2.00016。小网格解析解检验离散公式，大网格逐点比对直接覆盖新路径。[独立 Python 公式](../tests/cli.py)还检验 5 个自适应入口及不稳定步长拒绝。
- [测试记录](../evidence/hybrid-stability/validation.log)含 Release、显式 SIMD、Debug ASan/UBSan 与干净副本复验。禁用 MPI 环境中的泄漏检测，未做 ThreadSanitizer 或多节点测试。错误记录拒绝测试见 [jitter_records](../tests/jitter_records.py) 和 [wave_records](../tests/wave_records.py)。

## 在项目根目录复现

仅回放归档时使用 Python 3.12，出图需 Matplotlib 和 NumPy。换字体、绘图库版本后应以数值表为准。

```bash
set -eo pipefail
data=evidence/hybrid-stability
out=build-hybrid/stability-replay
mkdir -p "$out"
python3 -B scripts/jitter_report.py "$data/screen" "$out"
python3 -B scripts/wave_report.py "$data" "$out"
python3 -B scripts/wave_report.py "$data" "$out" --confirm
~/.venvs/science/bin/python -B scripts/wave_plot.py "$data" "$out/wave.png"
for f in jitter.csv summary.csv effects.csv batch.csv profile.csv confirm-summary.csv confirm-effects.csv confirm-batch.csv; do
  cmp "$out/$f" "$data/$f"
done
```

编译和验证可在不采集性能数据时单独执行。显式 SIMD 在单独目录用 `-DHEAT2D_SIMD=ON`，消毒器配置见[前一轮的 Debug 命令](hybrid-budget.md)。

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
for mode in adaptive-v3.2 adaptive-v3.1; do
  for p in 1 2 3 4 8; do
    mpirun --bind-to none -n "$p" build-hybrid/heat2d_hybrid --threads "$((8/p))" \
      --schedule "$mode" verify | cmp - evidence/convergence.csv
  done
done
for n in 1023 1024; do
  build-hybrid/heat2d_solve pulse "$n" 65 1e-7 > build-hybrid/check-serial.csv
  mpirun --bind-to none -n 2 build-hybrid/heat2d_hybrid --threads 2 \
    --schedule adaptive-v3.2 pulse "$n" 65 1e-7 | cmp - build-hybrid/check-serial.csv
done
```

新采集需要 Linux 的 `taskset`、`/proc/pressure/cpu`、`getrusage` 和至少 16 个可见核心。先结束其他编译、计时与回归作业。下面的电源字符串只写入实验记录，按实际计划填写。在一个新终端执行，保持三阶段源文件和可执行文件不变。

```bash
set -eo pipefail
trial=$(mktemp -d build-hybrid/stability.XXXXXX)
python3 -B scripts/stability_run.py "$trial/screen" --build build-hybrid --power 'Windows Balanced'
python3 -B scripts/wave_run.py build-hybrid "$trial/screen" "$trial/paired" --power 'Windows Balanced'
python3 -B scripts/wave_run.py build-hybrid "$trial/screen" "$trial/confirm" --power 'Windows Balanced' --confirm
cmp "$trial/screen/binary.txt" "$trial/paired/binary.txt"
cmp "$trial/screen/binary.txt" "$trial/confirm/binary.txt"
python3 -B scripts/jitter_report.py "$trial/screen" "$trial"
python3 -B scripts/wave_report.py "$trial" "$trial"
python3 -B scripts/wave_report.py "$trial" "$trial" --confirm
~/.venvs/science/bin/python -B scripts/wave_plot.py "$trial" "$trial/wave.png"
```
