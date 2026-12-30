# 快轮损失来自哪里，负载应当调整几次

**2026-12-26 · H41、H42**　测试 2048² 内点、96 步、4 个 MPI 进程、每进程 2 个 OpenMP 线程。已有的 [V3.4](hybrid-rounds.md) 通过周期性反馈缩短了部分慢轮，但快轮有额外成本。本次把反馈次数、计时分段和时间分块深度拆开考察。

**建议**　在这台机器上优先试 `--schedule adaptive-block8`。三种布局的独立编译对照中，它比 `--schedule adaptive` 的中位耗时低 7.89%～12.16%，P90 低 0.91%～12.59%。两种布局的 P90 对批次很敏感，不能承诺长尾一定改善。因此保留 V3.4 的 `adaptive` 入口，未指定策略仍为 `baseline`。

![各绑核布局的 P10、中位数、P90 和超限轮数](../evidence/hybrid-cadence/cadence.png)

**后续复核**　H43～H44 固定八步内核，定位 [front 连续慢轮和调整时点](hybrid-front.md)。复测本页原版请在独立工作树使用 `48ff5de`。

## 先看可重复性

每版每布局各 8 批、每批 8 轮。以下均为毫秒，四个模式使用独立编译的可执行文件，均含真实调度开销。`fixed` 指 V3.3 在四步探测后固定分行，区别于不探测的默认入口。`once` 只在第 12 步调整一次。`periodic` 是 V3.4，先测到第 12 步，再每 16 步重新估计。`steady8` 直接从八步块开始，在第 8、24 步重估，剩余完整块沿用同一内核和分工。

| 布局 | 统计量 | fixed | once | periodic | steady8 |
|---|---|---:|---:|---:|---:|
| spread | P10 | 77.93 | 77.91 | 76.72 | 68.94 |
| | 中位数 | 82.16 | 88.91 | 81.58 | 74.28 |
| | P90 | 90.58 | 129.45 | 97.23 | 93.34 |
| front | P10 | 76.25 | 80.34 | 79.79 | 69.49 |
| | 中位数 | 83.96 | 95.04 | 88.23 | 77.50 |
| | P90 | 124.62 | 121.46 | 109.73 | 95.91 |
| back | P10 | 78.01 | 77.48 | 78.85 | 69.83 |
| | 中位数 | 83.41 | 86.69 | 83.05 | 76.50 |
| | P90 | 120.47 | 123.64 | 91.37 | 90.54 |

[完整分位数](../evidence/hybrid-cadence/summary.csv)与[逐批数据](../evidence/hybrid-cadence/batches.csv)显示，单次调整在正式对照中没有保住筛选时的优势。相对周期性调整，单次的中位数增加 4.38%～9.00%，P90 增加 10.69%～35.32%。因此单独减少调整次数没有解决问题。新方案同时改变了块深度、测量内核和调整次数，不能把全部收益归因于其中一项。

[敏感性分析](../evidence/hybrid-cadence/relative.csv)按相同布局、相同批号，将四个完整作业一起移除，重算剩下 56 轮的分位数。表中变化为 `100 × (新 / periodic − 1)`，负值表示耗时下降。每批的八个样本可能相关，以下区间用于检查对单批的依赖程度，不代表置信区间。

| 布局 | 中位数变化 | 中位数下降批数 | 去一批后变化范围 | P90 变化 | P90 下降批数 | 去一批后变化范围 |
|---|---:|---:|---:|---:|---:|---:|
| spread | −8.94% | 7/8 | −9.68%～−7.25% | −4.00% | 5/8 | −6.42%～+1.69% |
| front | −12.16% | 7/8 | −14.26%～−11.42% | −12.59% | 7/8 | −13.17%～−11.39% |
| back | −7.89% | 8/8 | −9.91%～−6.16% | −0.91% | 4/8 | −1.83%～+4.02% |

独立对照中，periodic 和 steady8 超过 120 ms 的次数均为 3/192。相对 MAD 在三种布局均上升。新方案对典型耗时的改善比对极慢轮的改善更可靠。快轮用 P10 度量，未按阈值删除样本。

## 在同一作业内换顺序，再检验一次

[交错复测](../evidence/hybrid-cadence/paired.csv)使用同一可执行文件、同一进程及相同的初场。每布局启动 4 个 MPI 作业，按 ABBA 轮换正序和逆序。每作业为四种模式各预热一次，再运行 8 轮，每轮每模式一次。各策略均匀轮换位置。各列先独立取分位数，最后一列才按作业和重复序号一一配对。

| 布局 | periodic → steady8 中位 ms | 中位数变化 | P90 ms | P90 变化 | steady8 胜出 |
|---|---:|---:|---:|---:|---:|
| spread | 81.08 → 73.19 | −9.74% | 104.20 → 89.54 | −14.06% | 25/32 |
| front | 79.86 → 72.10 | −9.71% | 100.92 → 113.03 | +12.00% | 25/32 |
| back | 77.66 → 71.28 | −8.21% | 83.13 → 82.30 | −1.01% | 29/32 |

共 79/96 对更快。front 的反例集中于[第四批](../evidence/hybrid-cadence/paired/front/raw/4A.csv)。steady8 头三轮分别约 153.20、116.74、114.74 ms，随后五轮为 67.66～72.54 ms。periodic 同批第二轮也达到 135.74 ms。保留全部样本。仅凭启动前空闲和作业级资源数据无法判断这几轮是否受到调度或共享资源干扰。独立编译与同作业对照都支持典型耗时改善，P90 对实验顺序和负载更敏感。

## 如何从单次、周期性调整走到两次调整

下面三次筛选分别在 spread 布局完成。每个单元格是 32 轮的中位数 / P90，单位 ms。每组各有同期 periodic，比较只在组内进行。

| 试验 | 同期 periodic | 候选一 | 候选二 | 候选三 |
|---|---:|---:|---:|---:|
| [计时分段](../evidence/hybrid-cadence/isolate) | 83.37 / 105.31 | fixed 87.08 / 139.71 | once 79.62 / 96.35 | frozen 91.52 / 126.55 |
| [探测与块深度](../evidence/hybrid-cadence/trial) | 81.78 / 99.74 | twice 84.01 / 121.35 | direct4 86.58 / 122.26 | direct8 94.94 / 131.82 |
| [计时内核与重估频率](../evidence/hybrid-cadence/match) | 91.57 / 127.71 | steady8 75.04 / 103.53 | sparse8 75.96 / 111.78 | regular8 78.53 / 118.98 |

1. frozen 沿用周期性的窗口与计时，始终按最初分工执行。它相对 fixed 的中位耗时更高，P10 却从 77.30 降到 76.03 ms。二者分开启动，编译器也可能消除未使用的决策运算。无法把差值直接解释为一次计时调用的成本。once 小样本占优，但独立复测中它有 27/192 轮超过 120 ms，periodic 只有 3/192 轮。
2. 上轮有一部分进程在第二次修正时又改回了方向。twice 只保留 V3.4 的第 12、28 步两次调整。direct4 和 direct8 从均分开始，分别用四步块和八步块推进 8+16 步，调整两次，再切入不计时的同深度循环。direct8 有最低的快轮耗时，P10 为 67.56 ms，但 11/32 轮超过 120 ms。只强调快轮会选错方案。
3. 最后一组让所有完整八步块使用相同的带计时模板，避免前段估计与后段计算走不同代码。steady8 只在 8、24 步调整。sparse8 追加 56、88 步，regular8 在第 24 步后每 16 步追加一次。两次调整在本组中位数和 P90 均最低，进入独立复核。三个阶段之间机器负载与编译代码不同，尚不能单独量化模板切换造成的损失。

## 源码与设计取舍

- [执行入口](../src/mpi_hybrid.hpp)中，`parse_schedule` 把 `adaptive-once` 映射到已有单次分行逻辑，把 `adaptive-block8` 映射到 `Schedule::steady8`。后者要求多进程、每进程两线程、最小分区至少 128 行、64～191 步，且估算的最大双层线程工作集 `16 × (nx+2) × ceil(ceil(ny/P)/T)` 超过 4 MiB。各进程取相同的全局分区条件，不需要临时集体投票。其他情况沿用原分支。
- `hybrid_detail::adapt` 以 `run_blocks<true,8,true,true>` 先推进一个块，再推进两个块，两个窗口结束时用[原有分行公式](hybrid-rounds.md)重估。第一个模板参数使每个完整块保留线程时钟读数，最后两个参数使 MPI 交换提前。更新发生在已完成交界计算的整块边界，分行可以为负，进程的邻居和 MPI 消息顺序不变。
- 以 96 步为例，原周期性策略包含四步探测和 23 个四步块，重估 6 次。新方案的 12 个八步块按 1、2、9 分为三段，重估 2 次。每个完整块两次显式屏障，块内屏障由 46 次降至 24 次，另有进出并行区的同步。全部推进真实温度场，每个 rank 仍需 192 次 `MPI_Sendrecv`。该改动降低了分段和同步次数，仍会读取计时器。两次反馈后若局部速度再次改变，剩余块可能失衡。
- 需求变化时，调整窗口看 `adapt` 中的块数，改变移交限值看 [feedback_shift](../src/adaptive_policy.hpp)，修改总步数需要复核尾部 4、2、1 步的组合。改深度前先证明主线程两端和内部线程交界不会覆盖未读数据。
- 源码对照采用 [Athena++ v24.0 的任务计时](https://github.com/PrincetonUniversity/athena/blob/v24.0/src/task_list/task_list.cpp#L35-L43)和[调整间隔检查](https://github.com/PrincetonUniversity/athena/blob/v24.0/src/mesh/amr_loadbalance.cpp#L49-L63)。参考计时与触发调整分开的做法，Heat2D 只在进程内移动行边界。未复制或编译上游代码，仓库采用 [BSD-3-Clause](https://github.com/PrincetonUniversity/athena/blob/v24.0/LICENSE)。

## 计时边界

[采集脚本](../scripts/cadence_run.py)在单机 WSL2 Ubuntu 24.04、Ryzen 9 8945HX、Windows 平衡电源模式、GCC 13.3、Open MPI 4.1.6 上运行。C++17 Release，`-O3 -DNDEBUG -fopenmp -ffp-contract=off`，关闭工程显式 SIMD。按 WSL 报告的核心分组，front 取前八个，back 取后八个，spread 取编号为 1、3、…、15 的八个，每组用一个逻辑 CPU。用 taskset、显式 OMP_PLACES、OMP_PROC_BIND=close、OMP_DYNAMIC=false、GOMP_SPINCOUNT=300000、MPI `--bind-to none` 固定运行环境。每个作业检查实际亲和性。启动前 0.5 s 所选 CPU 平均忙度 ≤5%、最高 ≤25%、无换页。156 个作业运行期间无换页。

[独立驱动](../tools/tail_snapshot.cpp)按模式单独编译，每个作业一次预热、八次计时，按平衡序列轮换四个候选。正式对照的后四批反转序列，三种布局也轮换顺序。每种策略每个位置出现两次。计时包围完整推进，取进程最大值，保留调度、内部计时和通信，关闭轨迹写出。初场重置、外部起跑屏障、收集两层、误差检查和最终归约在外。分位数用线性插值，MAD 除以中位数得到相对 MAD。独立作业按批比较，同进程[交错驱动](../tools/hybrid_adaptive.cpp)才计算逐轮胜率。详细编译标识和 CPU 序列见 [environment.txt](../evidence/hybrid-cadence/confirm/environment.txt) 和每个布局的 `raw/load.csv`。

## 怎样验证改调度没有改数值解

- 全部 1,536 轮实验由 384 轮筛选、768 轮独立编译复核、384 轮同作业复测组成。每轮分别收集当前层和前一层，与串行全场比较，最大绝对差都是 0。使用 NumPy 2.5.5 从原始数据单独复算 36 组样本数、P10、中位数、P90、相对 MAD 和超过 120 ms 的轮数，与回放表一致。
- [双层记录](../evidence/hybrid-cadence/fields.log)合计 7,375 次检查，最大绝对差 0。既有调度 2,514 次、分块 4,838 次、新增 23 次。新测试覆盖 64～71 步所有余数、95、96、191 步、63 和 192 步回退、4 MiB 两侧、最小分区 127/128 行、连续调用和强制跨块正负极限移交。检查源代码见 [cadence 与 eigenmode](../tests/wave_fields.cpp)。
- N=1024、2×2、95 步的离散正弦模态使用 `g=1−8r sin²(π/(2N))`，独立计算第 94、95 步的温度场 `gᵏ u₀`。八步版和周期版各层最大误差均为 1.22125×10⁻¹⁵。使用[解析基准](../evidence/convergence.csv)检查四个入口、五种布局，[20 张收敛表](../evidence/hybrid-cadence/convergence.log)逐字节一致，N=128 末阶 2.00016。另测 N=1023 和 1024 的 65 步脉冲，三个入口共 6 组输出匹配串行。小网格收敛证据和实际进入新分支的大网格检查互相补充。
- [测试记录](../evidence/hybrid-cadence/validation.log)包含严格警告 Release 81/81、启用显式 SIMD 的 Release 112/112、Debug 混合 ASan + UBSan 55/55 以及干净副本的 9/9 项专项测试。9 个自适应入口对独立 Python 公式的 81 份输出最大差不超过 9.72×10⁻¹⁵，全部 9 次不稳定时间步均被拒绝。使用 `git archive 48ff5de` 构建后，4 张数据表与图逐字节一致。全部 16 个独立编译变体的驱动和两份头文件均能从版本库还原并匹配记录。

## 从存档回放

使用 Python 3.12，从仓库根目录执行。回放表只需标准库，出图需要 Matplotlib。干净副本的图像检验使用同一版本和字体环境。

```bash
set -eo pipefail
data=evidence/hybrid-cadence
out=build-hybrid/cadence-replay
python3 -B scripts/cadence_report.py "$data" "$out"
for f in "$data"/*.csv; do cmp "$f" "$out/$(basename "$f")"; done
~/.venvs/science/bin/python -B scripts/cadence_plot.py "$out/summary.csv" "$out/cadence.png"
python3 -B tests/cadence_records.py -v
```

## 编译和数值核验

第一组为 Release 严格警告构建。另用 `build-hybrid/full` 打开 `HEAT2D_SIMD` 做全量回归。Debug 混合专项见[消毒器构建方式](hybrid-budget.md)，加入两项新 MPI 分区测试。临时关闭 MPI 泄漏检测，未运行 ThreadSanitizer。

```bash
set -eo pipefail
cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build build-hybrid -j 4
ctest --test-dir build-hybrid --no-tests=error --output-on-failure
(
  export OMP_DYNAMIC=false OMP_WAIT_POLICY=PASSIVE
  for t in 1 2 4 8; do for p in 1 2 3 4; do
    if ((p*t<=8)); then mpirun --bind-to none -n "$p" build-hybrid/adaptive_fields "$t"; fi
  done; done
  for pt in '2 2' '2 3' '3 2' '2 4'; do
    read -r p t <<<"$pt"
    mpirun --bind-to none -n "$p" build-hybrid/wave_fields "$t"
  done
  for p in 2 3; do mpirun --bind-to none -n "$p" build-hybrid/wave_fields 2 cadence; done
  for mode in adaptive adaptive-v3.3 adaptive-once adaptive-block8; do
    for p in 1 2 3 4 8; do
      mpirun --bind-to none -n "$p" build-hybrid/heat2d_hybrid --threads "$((8/p))" \
        --schedule "$mode" verify | cmp - evidence/convergence.csv
    done
  done
  for n in 1023 1024; do
    build-hybrid/heat2d_solve pulse "$n" 65 1e-7 > build-hybrid/check-serial.csv
    for mode in adaptive adaptive-once adaptive-block8; do
      mpirun --bind-to none -n 2 build-hybrid/heat2d_hybrid --threads 2 \
        --schedule "$mode" pulse "$n" 65 1e-7 | cmp - build-hybrid/check-serial.csv
    done
  done
)
```

## 重新采集性能

> `cadence_run.py` 的旧版基线需要原开发历史。当前快照可直接回放存档，详见[复现范围](evidence.md#snapshot-scope)。

在含 `23931e2` 的本地 Git 仓库用 `48ff5de` 或源码相同的版本。需要 GNU patch、Ninja、GCC、Open MPI、taskset、Linux `/proc/pressure/cpu` 和 16 个可见核心。先完成编译和数值测试，在没有其他编译或基准任务时单独测量。按实填写电源模式，脚本不改变它。每组使用新的目录，留存失败和成功记录。

```bash
set -eo pipefail
trial=$(mktemp -d build-hybrid/cadence.XXXXXX)
for stage in isolate trial match confirm paired; do
  python3 -B scripts/cadence_run.py build-hybrid "$trial" "$stage" --power 'Windows Balanced'
done
python3 -B scripts/cadence_report.py "$trial" "$trial"
~/.venvs/science/bin/python -B scripts/cadence_plot.py "$trial/summary.csv" "$trial/cadence.png"
```

前三组保留 `23931e2` 的基准头文件或从该版本应用[探测原型](../evidence/hybrid-cadence/trial/variant.patch)、[同内核原型](../evidence/hybrid-cadence/match/variant.patch)，所有原型只作用于临时目录。confirm 取当前头文件，四个二进制的驱动只有所选枚举值不同。paired 重新构建同一程序，通过 `cadence-time` 轮换。硬件和负载会改变运行时间，重测时应在同一阶段、同一布局下比较。

**当时的后续计划**　优先复核 front 布局中几轮连续变慢的情况，在八步块下单独改变重估时点，对齐各线程每行时间、MPI 晚到和宿主运行状态。保留实际慢轮并扩大批次数，验证后再决定是否调整 `adaptive` 的入口。
