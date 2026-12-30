# 自适应调度 V2 与固定组合版的开销对照

本文保存 H31～H32 的 V2 测量与当时的测试数量。此页采集脚本和存档继续用 `adaptive` 表示 V2。求解器命令行的 `--schedule adaptive` 已更新为 [V3.4](hybrid-rounds.md)，`--schedule adaptive-v3.3` 复测 [V3.3](hybrid-tail.md)，用 `--schedule adaptive-v3.2` 复测 [V3.2](hybrid-stability.md)，用 `--schedule adaptive-v3.1` 复测 [V3.1](hybrid-budget.md)。

**本机结论**　加入固定 `combined` 后，仍需要控制选择成本。9 种实际触发选择的配置各跑两批，V2 在 144 对同轮比较中有 83 次快于固定组合版，V1 只有 65 次。V2 在 18 组中有 13 组的中位耗时低于固定组合版。差距较小，仍有配置两批都退步。保留默认 `baseline`，通过 `--schedule adaptive-v2` 显式启用 V2，用 `--schedule adaptive-v1` 运行旧策略。

[分行与调度源码](../src/mpi_hybrid.hpp) · [决策条件](../src/adaptive_policy.hpp) · [V1 报告](hybrid-adaptive.md) · [实测记录](../evidence/hybrid-selection/validation.log)

![两批完整推进耗时与四种策略的比较](../evidence/hybrid-selection/selection.png)

图中比值为对照组耗时中位数除以 V2 耗时中位数，超过 1 表示 V2 更快。右侧次数按相同配置、相同批次、相同轮次逐对比较。每组只有 8 对，耗时中位数较低和胜出过半可能给出不同判断。

## 控制实验

| 策略 | 做法 | 相对固定 combined 的同轮胜出 | 中位耗时低于固定版 |
|---|---|---:|---:|
| combined | 主线程固定少分 1/16，每步交替遍历行 | 基准 | 基准 |
| legacy（V1） | 旧版先测通信与计算，再比较 2～4 种方案 | 65/144 | 7/18 |
| expanded（仅实验） | 在 V1 列表追加真正的 combined，仍逐窗口归约 | 63/144 | 7/18 |
| adaptive（V2） | 从 combined 起步，每段与一种动态方案比较，合并归约并限制切换 | 83/144 | 13/18 |

四者用同一程序和同一批数据交错计时。直接对比 V1，V2 赢了 83/144 对，14/18 组中位耗时降低。直接对比 expanded，V2 赢了 95/144 对。三种新矩形网格合计 48 对，V2 对固定版赢 27 次，对 V1 赢 25 次。没有把不同机器或不同批次的绝对时间混在一起比较。

下表为[两批中位耗时](../evidence/hybrid-selection/summary.csv)，按 A / B 排列，单位 ms。P×T 表示 MPI 进程数 × 每进程线程数。最后两列按[原始轮次](../evidence/hybrid-selection/timings.csv)统计 A、B 两批共 16 次比较，详细比值范围见[配对表](../evidence/hybrid-selection/effects.csv)。

| 内点 | 步数 | P×T | 固定 combined | V1 | expanded | V2 | V2 胜 V1 | V2 胜固定版 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 256² | 512 | 4×2 | 8.37 / 8.57 | 8.86 / 8.19 | 8.39 / 8.76 | 8.37 / 8.07 | 8/16 | 12/16 |
| 1024² | 192 | 4×2 | 69.21 / 48.70 | 70.06 / 52.83 | 68.33 / 51.89 | 67.57 / 46.88 | 12/16 | 8/16 |
| 1024² | 768 | 4×2 | 183.68 / 222.45 | 201.46 / 223.56 | 192.25 / 233.14 | 183.29 / 236.22 | 9/16 | 7/16 |
| 2048² | 96 | 4×2 | 133.01 / 143.80 | 142.53 / 145.52 | 156.92 / 138.51 | 139.76 / 150.20 | 8/16 | 6/16 |
| 1024² | 192 | 2×4 | 48.42 / 59.38 | 47.07 / 53.74 | 46.03 / 60.93 | 46.45 / 55.70 | 9/16 | 12/16 |
| 769×515 | 257 | 3×2 | 27.52 / 30.16 | 28.45 / 30.37 | 27.56 / 30.67 | 26.88 / 29.55 | 12/16 | 11/16 |
| 897×639 | 641 | 4×2 | 124.76 / 84.21 | 115.47 / 82.88 | 88.47 / 80.80 | 123.20 / 81.35 | 9/16 | 10/16 |
| 1153×389 | 1051 | 2×4 | 105.77 / 100.23 | 104.87 / 98.29 | 105.57 / 98.30 | 104.54 / 96.12 | 8/16 | 11/16 |
| 385×263 | 1091 | 4×2 | 24.54 / 25.59 | 26.21 / 27.38 | 25.02 / 26.75 | 24.72 / 26.81 | 8/16 | 6/16 |
| 640² | 48 | 4×2 | 4.45 / 4.60 | 5.05 / 5.06 | 4.94 / 5.02 | 5.52 / 5.11 | 7/16 | 4/16 |
最后一行 640² 只有 48 步。三种自适应路径都直接调用 baseline，固定版仍使用 combined。这一行展示回退及计时波动，未计入 144 对有效比较。新矩形网格为 897×639、1153×389 和 385×263。

### 为什么旧版容易落后

1. **候选不完整。** [旧版记录](../evidence/hybrid-adaptive/decisions.csv)中，400 条有效进程建议有 325 条高于固定移交量。旧 ID 3 虽然也交替扫行，但使用现场估算的行数。固定组合版使用 `floor(ceil(n/T)/16)` 行，两者可能差很多。新 ID 4 直接调用 `run<Schedule::combined>`，不受现场估计影响。
2. **扩充列表要付出代价。** expanded 在 224 个有效决策段中选中固定版 70 次，但与固定版的整体比较没有改善。为让交替遍历覆盖正反两个方向，expanded 的窗口统一为偶数步。V1 不含反向候选时允许奇数窗口。工作集在 1～4 MiB 范围内且满足反向筛选时，两者使用相同宽度。其他配置还受窗口宽度影响，因此这个对照不能单独量化候选本身的贡献。
3. **短窗口的赢家不一定适合后续几百步。** 每个进程分别估算通信和行计算代价，MPI 调用时间也会包含邻居到达偏差。即使两段选中同一个动态策略 ID，各进程移交的行数也可能改变。V2 对切换要求两次确认，继续采用动态方案时保留各进程的实际移交量。

### 节省了哪些开销

[各组成本表](../evidence/hybrid-selection/costs.csv)分别记录了计时轮的工作量和独立诊断轮的归约耗时。以下统计只含真正执行选择的配置。每种方法有 144 次求解、224 段、76,800 个有效时间步。

| 指标 | V1 | expanded | V2 |
|---|---:|---:|---:|
| 处于选择阶段的有效步数 | 8,604 | 10,188 | 2,624 |
| 选择阶段的 MPI_Allreduce 调用数 | 2,555 | 3,227 | 224 |
| OpenMP 并行区进入次数 | 3,003 | 3,675 | 1,328 |
| 相邻段最终策略或任一进程分行量发生变化 | 71/80 | 64/80 | 17/80 |
| 选中固定版的段数 | 0 | 70 | 166 |
| 各配置批次归约累计时间的中位数（µs/求解） | 829.64 | 1,031.89 | 66.81 |

每个选择窗口都在推进真实时间步，前缀占比从 11.20% 降到 3.42%，不能将这部分步数全部当成额外成本。并行区次数按调用路径复算，OpenMP 运行库可以复用线程。切换只统计相邻段的最终策略 ID 或实际移交行数变化，不包含段内试跑和两次独立求解之间的重新启动。

在独立诊断中，各进程累加本次求解内所有选择归约的时间，再取最大进程值，最后取同批 4 次诊断的中位数。18 组均下降，先逐组算 `1 − V2/V1` 再取中位数为 **91.26%**。其中也包含等待其他进程到达的时间。此指标不代表网络时延或完整求解的加速幅度。实际切换的缓存代价未单独测量。

### 哪些问题仍存在

- 1024²、4×2、192 步，V2 较 V1 两批中位耗时降低 3.55% 和 11.25%，较固定版降低 2.37% 和 3.73%。改成 768 步后，A 批比 V1 快 9.02%，B 批慢 5.66%。同一工作集的收益随批次改变。
- 2048²、4×2、96 步，V2 相对固定版多耗时 5.07% 和 4.45%。16 次里 13 次最终仍选固定版，但每次都已用前 12 步比较方案，占总步数 12.5%。这组没有跨段切换，进一步限制段间切换无法消除这里的损失。即使归约次数降到 1，重复进入并行区、试跑时改变分工以及系统噪声仍可能抵消收益。尚无法精确分摊这几项。
- 897×639 的 A 批，expanded 中位数 88.47 ms，V2 为 123.20 ms。B 批两者仅差 0.54 ms。采集中没有删除异常轮次。两批不足以证明 V2 在所有环境中更快，尤其是已知最优固定方案的重复算例。

## V2 的具体决策

1. **统一启用条件。** MPI 进程数、线程数和进程分区固定不变。少于 64 步、单进程、单线程或最小分区行数不足线程数的 4 倍时直接运行默认版。仍以 512 步为一个调整周期，末尾不足 64 步则并入前段。各进程用同一份全局分区表做判断。
2. **从固定组合版起步。** 每次调用独立初始化。当前采用固定版时，先用均分 overlap 实算 4 步，按[原分行公式](hybrid-adaptive.md)估计主线程与最慢工作线程的完工时间差。移交上限从主线程原始份额的 1/4 收紧到 1/8。用最大分区估算每线程双层字节数。大于 1 MiB 且不超过 4 MiB 时，动态候选采用交替扫行（ID 3），其余使用顺序扫行（ID 2）。固定组合版（ID 4）始终参与比较。
3. **用相反顺序做两次验证。** A 是当前方案，B 是另一方案。试跑次序为 A、B、B、A，每个窗口 2 步。每个进程以 MPI_Wtime 记录四个本地时间，单次 MPI_Allreduce 对四项分别取 MPI_MAX。四个窗口之间不再逐次全局等齐。邻居到达的偏差可能传递到下一个窗口，评分只用于本段选择。各 rank 对最终策略达成一致，本地移交量可不同。
4. **设置切换门槛。** 只有 `b1 < 0.95 × a1` 且 `b2 < 0.95 × a2` 才换到 B。恰好 5%、平局或无效读数均保留 A。若上段选中动态分行，直接沿用上段各 rank 的行数与固定版比较，省去 4 步探测。因此每段选择占 12 步或 8 步。动态分行持续获胜时不会重估行数，这种策略可能对缓慢变化的负载反应偏迟。
5. **不回滚场。** 每个阶段按实际步数推进，试跑后只执行剩余步。每个时间步仍交换幽灵行，线程只从旧层取数并写入新层，步末同步后再交换指针。试跑和策略切换不改变边界条件、稳定性限制或物理时间步。

以[逐进程记录](../evidence/hybrid-selection/decisions.csv)的 A 批 1024²、4×2、192 步第 4 轮为例。四个窗口的最大进程耗时依次为 830.71、639.53、657.83、732.78 µs。两组都越过 5% 门槛，余下 180 步用动态分行配合交替扫行。此处策略编号是 ID 3。ID 4 使用固定移交量，两者共享相同的列内更新公式。

参考阅读 [GROMACS v2024.4 的动态均衡回退与短期复核](https://github.com/gromacs/gromacs/blob/55f3a10fbd95f8276fb4ad06c88064e285476578/src/gromacs/domdec/partition.cpp#L2855-L2938)。上游对每步计算周期做平滑并复核重复退步。Heat2D 借鉴再次确认的思路，自行设计正反顺序和阈值。5% 是本地实验参数。未复制或运行上游代码。

## 正确性与复现

在 WSL2 Ubuntu 24.04 项目根目录用普通用户执行。需要 CMake、Ninja、G++、Open MPI、OpenMP 和 Python 3.10+。实测 Ryzen 9 8945HX、Windows Balanced、GCC 13.3、Open MPI 4.1.6，见[编译命令与环境](../evidence/hybrid-selection/environment.txt)。正式计时关闭专用 SIMD 套件，编译器仍可自动向量化。

```bash
set -e
cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build build-hybrid -j 8
ctest --test-dir build-hybrid --no-tests=error --output-on-failure
export OMP_DYNAMIC=false OMP_WAIT_POLICY=PASSIVE
for t in 1 2 4 8; do
  for p in 1 2 3 4; do
    if ((p*t<=8)); then mpirun --bind-to none -n "$p" build-hybrid/adaptive_fields "$t"; fi
  done
done
for mode in adaptive-v2 adaptive-v1; do
  for p in 1 2 3 4 8; do
    mpirun --bind-to none -n "$p" build-hybrid/heat2d_hybrid --threads "$((8/p))" \
      --schedule "$mode" verify > "build-hybrid/$mode-$p.csv"
    cmp "build-hybrid/$mode-$p.csv" evidence/convergence.csv
  done
done
```

- [策略测试](../tests/adaptive_policy.cpp)检查两次都胜出、单次异常、门槛相等和无效计时。[双层测试](../tests/adaptive_fields.cpp)遍历 V1、expanded 与 V2，包含单行、非整除、0 步、奇偶续算、多段推进、跨进程决策一致、分行保留和统计路径。[11 种布局合计 1,128 次检查](../evidence/hybrid-selection/fields.log)与串行两层最大差均为 0。
- [独立 Python 基准](../tests/cli.py)对 V1 和 V2 各检查 8 个脉冲和正弦输入，包括 577 步，最大差 5.55×10⁻¹⁶，并拒绝不稳定步长。两版各 5 份[收敛结果](../evidence/hybrid-selection/convergence.log)与[串行表](../evidence/convergence.csv)逐字节相同。N=128 对解析解最大误差 5.68705×10⁻⁶，联合加密末阶 2.00016。跨编译器时先比较数值和阶次。
- [测量驱动](../tools/hybrid_adaptive.cpp)使用相同初场，每个方案在每个批次、配置、测量阶段预热 1 次。正式每种 8 轮，另跑 4 轮诊断。每种方案在每个位置各出现 2 次或 1 次，轮内各相邻有序对同样平衡。B 批反转配置并改变顺序。MPI 屏障后计整段推进并取进程最大值，包括探测、选择、切换和本地决策记录。场重置、最终收集、误差检查和输出在计时外。只有诊断阶段额外计各次选择归约。全部 640 次正式、320 次诊断的当前和上一层与串行全场最大差 0，预热另行检查。拒绝非有限值或超过 1e−12 的差值。
- ASan 和 UBSan 的复现命令见[混合调试](hybrid.md#debug-检查)。关闭退出时泄漏检查，未做数据竞态检测或跨节点验证。

### 离线复算

无需启动 MPI。图表需要带 Matplotlib 的 Python，例如 `~/.venvs/science/bin/python`。[审计程序](../scripts/selection_report.py)从探测值和窗口分数重新计算分行、候选和决策，检查每个进程、两层误差、时间步和归约计数。[反例测试](../tests/selection_records.py)在临时副本中引入缺行、伪造候选、跨进程决策冲突、计时错误等。

```bash
set -e
data=evidence/hybrid-selection
out=build-hybrid/selection-replay
python3 -B scripts/selection_report.py "$data" "$out"
for f in summary.csv effects.csv costs.csv; do cmp "$data/$f" "$out/$f"; done
python3 -B tests/selection_records.py -v
python3 -B scripts/selection_plot.py "$data" "$out/selection.png"
```

### 重新计时

需要 8 个可绑定的不同核心、Linux taskset、libgomp 和 Open MPI。[脚本](../scripts/selection_run.py)通过 [launch](../scripts/hybrid.py) 核验每个线程的绑核位置，选取 CPU 0、2、4、6、8、10、12、14 的前 P×T 个。请用新目录和实际电源标签，不覆盖原始样本。V1 的旧采集入口继续输出原始标签 `adaptive`，调用旧实现。新对照文件用 `legacy` 表示 V1。

```bash
set -e
run=build-hybrid/new-selection
python3 -B scripts/selection_run.py build-hybrid "$run" --power 'Windows Balanced'
python3 -B scripts/selection_report.py "$run" "$run"
python3 -B scripts/selection_plot.py "$run" "$run/selection.png"
```

**独立练习**　如果选择阶段最多占一段步数的 10%，在哪些情况下应该直接执行固定方案？先写预测和边界测试，再选新尺寸比较净收益，保留两层正确性检查。
