# 短算例何时值得试跑

本文保存 H33～H34 的实验与当时的测试计数。当前 `--schedule adaptive` 运行 [V3.4](hybrid-rounds.md)，`--schedule adaptive-v3.3` 复测 [V3.3](hybrid-tail.md)，用 `--schedule adaptive-v3.2` 复测 [V3.2](hybrid-stability.md)。

**复测 V3.1**　用 `--schedule adaptive-v3.1` 启用 V3.1。每次调用前按工作集与步数选择固定推进、4 步本地估计或完整试跑。默认仍是 `baseline`。已知某种固定分工适合反复运行的算例时，建议保留该固定方案作同机对照。V3、V2、V1 分别用 `--schedule adaptive-v3`、`--schedule adaptive-v2` 和 `--schedule adaptive-v1`。

[预算函数](../src/adaptive_policy.hpp) · [混合推进](../src/mpi_hybrid.hpp) · [V2 的限制](hybrid-selection.md) · [完整验证](../evidence/hybrid-budget/validation.log) · [复算表](../evidence/hybrid-budget/summary.csv)

## 当前入口速查

P 和 T 均大于 1 且最小分区至少有 4T 行时，按下表选择。任一条件不满足时维持 baseline。0 步不更新。W 是按均分估计的每线程最大双缓冲工作集。

| W | 直接 combined | 仅本地估计，无选择归约 | 完整试跑，每段 1 次选择归约 |
|---|---:|---:|---:|
| ≤ 1 MiB | 1～191 步 | 无 | ≥ 192 步 |
| > 1 且 ≤ 4 MiB | 1～119 步 | 无 | ≥ 120 步 |
| > 4 MiB | 1～63 步 | 64～191 步 | ≥ 192 步 |

本轮先开发 V3，发现大网格全跳过会退步，随后在 V3.1 只改表格最后一行的中间区间。[最终分支实测](#最终采用的-v31保留大工作集的本地分行估计)中，6 个配置合计快于 V2 107/192 次。2048²、96 步胜负各半。下文第一张图和追加复测表保留 V3 原始结果，不能将其 96 步结果当作 V3.1 数据。

## V3 的决策发生在第一个时间步之前

[上轮](hybrid-selection.md)有两种慢法。640²、48 步原本就没有试跑，V2 按 `baseline` 推进。2048²、96 步的 16 次中有 13 次最终选中 `combined`，每次仍要先跑 4 步通信与计算探测，再按 A、B、B、A 顺序各跑 2 步比较方案。12 步占 96 步的 12.5%。这些步骤都产生有效温度场，不能将这个比例直接换算成时间损失。

对 P 个 MPI 进程、每进程 T 个线程，网格有 nx × ny 个内点。用均分下最大分区的线程行数估计双缓冲工作集

`W = 2 × 8 × (nx + 2) × ceil(ceil(ny / P) / T)` 字节。

式中含两列左右边界。忽略上下幽灵行、调度数据和主线程让出的额外行。该估算用于分类，实际缓存占用与内存流量还受访问顺序和复用影响。分区把余行依次给排在前面的进程。每个进程都读同一份 `counts.front()` 和 `counts.back()`，分别得到最大和最少行数。若只看本进程的行数，临界点两侧的进程可能执行不同次数的集合通信而挂起。

| 条件，按优先顺序判断 | V3 行为 |
|---|---|
| 0 步、P 或 T 为 1、最小分区不足 4T 行 | 维持原 baseline 规则，0 步不更新 |
| 1 MiB < W ≤ 4 MiB | 最多 10% 有效步用于试跑，至少 120 步才启动 |
| 其余工作集 | 最多 6.25% 有效步用于试跑，至少 192 步才启动 |
| 有效布局低于对应步数门槛 | 整次调用直接执行固定 combined，选择记录为 ID 4，前缀和选择归约均为零 |
| 达到对应门槛 | 执行 V2 的探测、成对比较和两次胜出超过 5% 才切换的规则 |

V3 保留 V2 的工作集分段。中间范围的两个候选都正反交替扫行，主要差别是分行量。其余范围还会改变遍历方向，小网格每步又可能很短，因此先给更严格的预算。两个上限在计时前选定，用作可验证的工程假设。没有据此测出缓存容量或各机器通用的最佳门槛。

`max_prefix = 4 + 4 × 2 = 12`。最短段长按上限反推，分别为 12 × 10 和 12 × 16。每次仅在剩余步数至少为 `512 + 最短段长` 时切出 512 步，否则一次完成剩余步数。比如小工作集 703 步只做一次选择，704 步分成 512 和 192 两段。若动态方案留任，下一段实际只需 8 步，分段仍按最坏 12 步预算。每次独立调用重新判断。规则没有增加跨进程表决，也没有改变 P、T、物理时间步或稳定性条件。

## 试跑什么时候能收回成本

设 H 为试跑步数、S 为总步数、t₀ 为固定版每步时间。C 表示试跑阶段相对直接计算 H 步多付出的时间，包含分行变化、时钟读取、并行区进出和选择归约。若余下每步能省 Δt，净收益约为 `(S − H) × Δt − C`。当两种分工每步速度相近时，缩短试跑或直接采用固定分工更有希望。若动态分工优势足够大，跳过试跑反而会错过收益。

这里用试跑步数预算间接约束风险。启动时还不知道 C 和 Δt，代码不声称能保证壁钟开销低于 10% 或 6.25%。在 2048²、96 步的本轮两批独立诊断中，V2 选择归约的中位累计时间为 0.613 和 0.435 ms，V3 均为 0。每次进入并行区从 6 次降到 1 次。每步的边界交换仍需执行。归约包含进程间到达时间差，不能把诊断时钟从正式耗时直接扣除。

## 四种方法如何对照

[驱动](../tools/hybrid_adaptive.cpp)将固定 `combined`、原版 `v2`、统一 120 步门槛的 `steps` 和按工作集判断的 `adaptive` 放进同一二进制。`steps` 仅供实验。两种预算使用相同的短步回退方式。旧版 [V2 采集入口](../scripts/selection_run.py)仍将原策略记为 `adaptive`，在 [本轮采集入口](../scripts/budget_run.py)中用 `v2` 表示它。

- [实测环境](../evidence/hybrid-budget/environment.txt)为 WSL2 Ubuntu 24.04、Ryzen 9 8945HX、Windows Balanced、GCC 13.3、Open MPI 4.1.6，Release 用 `-O3 -ffp-contract=off`，关闭专用 SIMD 套件。按 P×T 取 CPU 0、2、4、6、8、10、12、14 的前若干个。逐线程核验绑定。
- [主实验](../evidence/hybrid-budget/timings.csv)共 16 种配置。每个配置、批次和测量阶段，每策略先预热 1 次。A/B 两批反向遍历配置，正式各 8 轮，独立诊断各 4 轮。轮内每种方法各出现一次，轮换位置和相邻顺序。不删慢样本。
- 以 MPI 屏障对齐，在 `MPI_Wtime` 内完整推进，取所有进程的最大时间。探测、选择、切换、写本地决策都计时。预留审计记录容量、初场重置、串行参考、最终收集、误差检查及写 CSV 在计时外。诊断轮额外计每次选择归约，取每进程累计值的最大值，再取 4 轮中位数。
- [复核程序](../scripts/budget_report.py)按输入尺寸独立推导分段、回退、前缀、候选、移交和保留规则。检查[每个进程的记录](../evidence/hybrid-budget/decisions.csv)与两层误差。按同一配置、批次、轮次做[配对](../evidence/hybrid-budget/effects.csv)。一组有 8 对，每个进程不单独算样本。

![各网格两批 V3 相对 V2 与固定版的耗时变化](../evidence/hybrid-budget/budget.png)

图中节时率为 `1 − V3 耗时中位数 / 对照耗时中位数`。正值代表 V3 节时，负值代表退步。图中 MiB 保留两位小数，选择使用精确字节数。

| 主实验分组 | 组数 | V3 快于 V2 的轮次 | V3 中位耗时较低的组数 | 各组节时率中位数 |
|---|---:|---:|---:|---:|
| 原本回退 baseline | 4 | 24/32 | 4 | +7.74% |
| 原本会试跑，现在直接 combined | 14 | 51/112 | 4 | −2.86% |
| 保留首次试跑，合并短尾段 | 4 | 18/32 | 3 | +0.74% |
| 启动与分段均未变 | 10 | 31/80 | 6 | +1.90% |
| 全部 | 32 | 124/256 | 17 | +0.33% |

[实际工作量](../evidence/hybrid-budget/costs.csv)按每个方法的 256 次正式求解求和。并行区次数由执行路径复算，运行库可以复用线程。

| 方法 | 试跑中的有效步数 | 选择 MPI_Allreduce | 进入 OpenMP 并行区 | 段间分工改变 / 段界 |
|---|---:|---:|---:|---:|
| V2 | 3,212 | 272 | 1,651 | 6/48 |
| 统一 120 步 | 2,280 | 192 | 1,242 | 5/32 |
| V3 | 1,520 | 128 | 908 | 3/16 |

**工作集判断的额外作用**　固定 4×2、128 步，384×321、1024²、1537×1441 的估计值依次为 0.24、2.00、4.25 MiB。仅 1024² 启动选择。与统一 120 步相比，V3 额外跳过 3 种配置的首次试跑和 703 步的一次尾段试跑。这 8 组中，V3 快于统一门槛 36/64 对，5 组中位耗时较低，组节时率中位数 +2.29%。样本较少，不能确认分档总能提高速度。

**波动与复测动机**　2048²、96 步时，V2 的两批耗时中位数为 138.62 / 139.53 ms，V3 为 142.19 / 154.34 ms。1571×1453、96 步时，V3 和固定版走同一计算内核，两批却分别慢 20.6% 和 16.5%。该网格 A 批固定版单次时间跨越约 42～95 ms。这个对照表明只看两批中位数可能把环境波动当成策略代价。保留这些数据，另做下列复测。

## 追加复测覆盖全部 9 种直接采用 combined 的配置

[复测脚本](../scripts/budget_confirm.py)重新启动 4 对 A/B 批次，每批每个配置各 8 轮，共 2,304 次求解。每行是 64 个同轮节时率 `1 − T(V3)/T(对照)` 的中位数。原始[四对批次](../evidence/hybrid-budget/confirm)全部保留。这里的统计量和主实验图中的两个中位数之比不同，主实验不参与下表计算。

| 内点 | 步数 | P×T | 对 V2 的配对节时率 | 赢 V2 的轮次 | 8 批中位耗时低于 V2 | 对固定 combined 的配对节时率 |
|---|---:|---:|---:|---:|---:|---:|
| 640² | 48 | 4×2 | +8.60% | 43/64 | 7 | +1.82% |
| 2048² | 48 | 4×2 | +7.09% | 43/64 | 6 | −0.92% |
| 321×257 | 64 | 4×2 | +4.95% | 36/64 | 7 | +2.17% |
| 2048² | 96 | 4×2 | −4.40% | 24/64 | 2 | −2.79% |
| 1571×1453 | 96 | 4×2 | −4.80% | 28/64 | 3 | −3.21% |
| 1024² | 119 | 4×2 | −0.44% | 31/64 | 5 | +0.40% |
| 384×321 | 128 | 4×2 | +0.49% | 33/64 | 4 | −1.41% |
| 1537×1441 | 128 | 4×2 | −1.19% | 30/64 | 4 | −0.83% |
| 577×449 | 191 | 3×2 | +0.96% | 33/64 | 4 | +0.90% |

[追加汇总](../evidence/hybrid-budget/confirmation.csv)还给出了每种对照下批次节时率的最小值、中位数和最大值。48 步收益来自改变了原来的固定回退方案。两个 96 步大网格取消全部试跑后，选择开销虽降，配对耗时依然退步。以 2048² 为例，V2 仍有 19/64 次选择动态顺序分行。分组是执行过程中产生的，快慢会影响选择，不能把选中后的速度差解释成纯粹的分行收益。为此又单独测试保留本地估计、取消跨进程选择的方案。

## 最终采用的 V3.1，保留大工作集的本地分行估计

V3 的复测提示，大工作集可能值得保留通信等待估计。新增 [local_probe](../src/adaptive_policy.hpp) 和 [adapt 的 lite 分支](../src/mpi_hybrid.hpp)。只在布局合格、W > 4 MiB 且 64～191 步时生效。4 个有效步按均分 overlap 执行，收集主线程通信、计算与最慢工作线程计算时间。用 [V2 分行模型](hybrid-selection.md)估算应转交的行数，至多让出主线程原份额的 1/8。各进程独立决定自己的分行量，在余下 S−4 步顺序扫行。进程边界、交换次数和各步物理依赖都保持一致。

每次从 6 个并行区降至 2 个，从 12 个试跑步降至 4 个，从 1 次选择归约降至 0 次。64 步刚好允许 4/64 = 6.25% 的预算。此分支放弃了比较两种扫行方式的机会，若分行估计不准，会沿用到本次调用末尾。其他尺寸走 V3 已测路径，尤其是两个 48 步算例都直接执行固定组合版。

[大工作集实验](../scripts/budget_local.py)用两对全新 A/B 批次，3 个已有配置加 3 个新矩形。每配置 32 轮共 768 次完整推进。和前两次采集分开统计，不能直接拿不同批次的毫秒数相减。这里的 `adaptive` 列仍为原 V3，`lite` 代表最终 V3.1。下表毫秒数是各自 32 次总耗时的中位数。最后三列先按同轮计算节时率，再取中位数，正值表示 V3.1 较快。

| 内点 | 步数 | P×T | V2 ms | V3.1 ms | 胜 V2 | 对 V2 | 对 V3 | 对固定 combined |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2048² | 96 | 4×2 | 158.98 | 164.66 | 16/32 | +0.24% | +6.79% | +7.21% |
| 1571×1453 | 96 | 4×2 | 69.51 | 62.70 | 19/32 | +3.75% | −5.44% | −1.53% |
| 1537×1441 | 128 | 4×2 | 97.41 | 88.66 | 17/32 | +1.42% | −2.50% | +0.32% |
| 1729×1601 | 80 | 4×2 | 90.00 | 86.13 | 17/32 | +3.29% | +5.10% | +0.39% |
| 1811×1381 | 113 | 2×4 | 72.60 | 64.47 | 16/32 | +1.36% | +3.55% | +7.48% |
| 1789×1617 | 168 | 3×2 | 189.18 | 177.33 | 22/32 | +3.56% | +1.15% | +4.38% |

[逐批计时](../evidence/hybrid-budget/local)和[统计表](../evidence/hybrid-budget/local.csv)显示，相对 V2、V3 和固定版，V3.1 分别赢 107、109 和 110 对，各有 192 对。对 V2 的 24 个配置批次中，15 组中位耗时降低。主实验采用 8 轮交错次序，新增实验仍沿用该方法。

**决策与限制**　保留这个低成本分支，因为在新旧网格中，相对 V2 的配对节时率中位数均为正，并且减少了同步依赖。2048² 的 32 对胜负各半，对 V2 的 4 个批次节时率从 −6.72% 到 +11.49%，总体耗时中位数仍高约 3.6%。两种中位数计算顺序不同，结论有分歧，不能断言这个算例已加速。1571×1453 相对固定版仍有退步。尚未在其他 CPU、跨节点或不同绑核下验证这些门槛。后续应在控制电源与后台负载的环境重测 96 步，并以固定版作为独立对照。

## 验证与复现

1. [策略测试](../tests/adaptive_policy.cpp)覆盖 1 和 4 MiB 的严格边界与超大行数。[双层测试](../tests/adaptive_fields.cpp)独立推导分段，检查 119/120、191/192、631/632、703/704 步、奇偶交换、零步重启、统计开关、混合布局退化及各线程行数。3×2 的特殊网格只让首进程多一行，覆盖门槛两侧。[11 种布局合计 2,514 次](../evidence/hybrid-budget/fields.log)，两层最大绝对差为 0。
2. [独立 Python 公式](../tests/cli.py)用相邻节点直接求和。四个自适应入口各测 9 个输入，含 65、577、704 步，最大差约 9.71×10⁻¹⁵，拒绝不稳定时间步。V2、V3、V3.1 共 15 份[收敛表比对](../evidence/hybrid-budget/convergence.log)与[串行表](../evidence/convergence.csv)逐字节一致。N=128 对正弦解析解误差 5.68705×10⁻⁶，时间步随网格间距平方缩小，末阶 2.00016。用解析解检验离散误差，用串行全场检验调度改动。
3. 主实验、诊断、追加复测和本地分行实验每次均收集当前及上一时间层，逐点比较，拒绝非有限值和绝对差超过 1e−12 的数据。已记录 4,608 次，最大差 0，预热另行检查。[记录测试](../tests/budget_records.py)同时复算存档并破坏合成副本，检验缺行、重复、顺序、选错回退、虚报试跑以及任一层误差超限的拒绝逻辑。

在 Linux 项目根目录使用 Bash、CMake、Ninja、G++、Open MPI、OpenMP 和 Python 3.10+。可先离线复算，除画图需要 Matplotlib 外仅用标准库。相同版本下表格应逐字节一致。

```bash
set -eo pipefail
data=evidence/hybrid-budget
out=build-hybrid/replay-budget
mkdir -p "$out"
python3 -B scripts/budget_report.py "$data" "$out" | tee "$out/summary.log"
python3 -B scripts/budget_confirm.py report "$data/confirm" "$out/confirmation.csv"
python3 -B scripts/budget_local.py report "$data/local" "$out/local.csv"
for f in summary.csv effects.csv costs.csv confirmation.csv local.csv summary.log; do
  cmp "$out/$f" "$data/$f"
done
python3 -B tests/budget_records.py -v
~/.venvs/science/bin/python -B scripts/budget_plot.py "$out" "$out/budget.png"
```

用独立目录编译与检查。若更换编译器，优先核对误差和收敛阶。`verify` 使用解析解，计时程序的 nx、ny 使用内点数。

```bash
set -eo pipefail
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
for mode in adaptive-v3.1 adaptive-v2 adaptive-v3; do
  for p in 1 2 3 4 8; do
    mpirun --bind-to none -n "$p" build-hybrid/heat2d_hybrid --threads "$((8/p))" \
      --schedule "$mode" verify > "build-hybrid/$mode-$p.csv"
    cmp "build-hybrid/$mode-$p.csv" evidence/convergence.csv
  done
done
```

重新测量需要 8 个可绑定的不同核心、taskset 与 libgomp。更新电源标签，使用新的输出目录，不要与编译或测试同时运行。[采集程序](../scripts/hybrid.py)会重设 OpenMP 环境并核对线程亲和性。时间结果随机器和批次改变。仓库中的主实验及复测使用提交 4b841ec 的求解内核，大工作集实验的 lite 实现随后在 9c2c062 接入当前 CLI。各采集入口保留实验时的列名。

```bash
set -eo pipefail
trial=$(mktemp -d build-hybrid/budget.XXXXXX)
python3 -B scripts/budget_run.py build-hybrid "$trial/main" --power 'Windows Balanced'
python3 -B scripts/budget_report.py "$trial/main" "$trial/main"
python3 -B scripts/budget_confirm.py collect build-hybrid "$trial/confirm" --power 'Windows Balanced'
python3 -B scripts/budget_confirm.py report "$trial/confirm" "$trial/confirmation.csv"
python3 -B scripts/budget_local.py collect build-hybrid "$trial/local" --power 'Windows Balanced'
python3 -B scripts/budget_local.py report "$trial/local" "$trial/local.csv"
~/.venvs/science/bin/python -B scripts/budget_plot.py "$trial/main" "$trial/budget.png"
```

用生产命令行复查恰好 4 MiB 和刚超过 4 MiB 的两个脉冲场。N 表示区间数，内点为 N−1。2×2 布局的 65 步分别走直接 combined 与 4 步本地估计。两份输出与串行 CSV 逐字节一致，见[测试记录](../evidence/hybrid-budget/validation.log)。

```bash
set -eo pipefail
for n in 1023 1024; do
  build-hybrid/heat2d_solve pulse "$n" 65 1e-7 > build-hybrid/budget-serial.csv
  mpirun --bind-to none -n 2 build-hybrid/heat2d_hybrid --threads 2 --schedule adaptive-v3.1 \
    pulse "$n" 65 1e-7 | cmp - build-hybrid/budget-serial.csv
done
```

另在 `build-hybrid/full` 以上述 Release 参数将 `HEAT2D_SIMD` 切为 ON 做全套回归。Debug 混合专项按下列命令执行，关闭 MPI 环境中的泄漏检测，未验证泄漏或数据竞争。

```bash
cmake -S . -B build-hybrid/san -G Ninja -DCMAKE_BUILD_TYPE=Debug \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS_DEBUG='-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -fno-pie' \
  -DCMAKE_EXE_LINKER_FLAGS=-no-pie
cmake --build build-hybrid/san -j 6 --target hybrid_fields heat2d_hybrid hybrid_diagnose \
  hybrid_balance hybrid_adaptive adaptive_policy adaptive_fields wave_fields hybrid_rounds
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 \
  ctest --test-dir build-hybrid/san -R '^hybrid_' --no-tests=error --output-on-failure
```
