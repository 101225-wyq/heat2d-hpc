# Heat2D 慢轮后换位，能否缩短整组求解时间？

**2026-12-26 · H47、H48**　沿用 [H45～H46](hybrid-position.md) 的八步内核和 front CPU 集合。新增一个独立的 Linux 实验驱动，在两次求解之间判断要不要换位。**保留原布局和默认求解器**。两次连续慢轮后再交换主线程位置，在第二批看起来有收益，独立复测中六次求解总耗时的中位数增加 6.50%，P90 增加 1.51%。

**后续对照**　这里的复测是新启动的作业批次，作业内仍有八组。[H49～H50](hybrid-isolation.md)让每组都重新启动 MPI，并增加前组强制换位后只测固定布局的对照。

## 先看独立复测

每组从同一布局 A 出发，连续执行六次独立的 2048² 内点、96 步求解，4 MPI ranks × 2 OpenMP threads。F 全程保持 A，不在线监测。e 在前四次求解中首次连续两次超过 100 ms 时，将每个 rank 内主线程、工作线程的 CPU 对调，保持到组末再还原。每组最多干预一次。每个作业包含四对，12 个新启动的作业共 48 对。下表包括未触发组。

| 复测策略 | 组数 | P10 (ms) | 中位数 (ms) | P90 (ms) | 单轮超过 100 ms |
|---|---:|---:|---:|---:|---:|
| F 固定 | 48 | 412.25 | 581.55 | 702.60 | 134/288 |
| e 连慢两轮后换位 | 48 | 428.53 | 619.35 | 713.24 | 157/288 |

- **能否自然恢复**　F 在组后用原始记录回放同一双慢规则，22 组满足条件。下一轮回到 ≤100 ms 的有 2/22，接下来两轮都达标的有 1/22。e 实际触发 27 组，分别是 5/27 和 2/27。两侧达到触发条件的组不同，不能把比例差直接归因于换位。e 的 27 组中有 21 组在第 2 轮末触发，其中只有 1 组接下来两轮都达标。见[自然恢复](../evidence/hybrid-recovery/natural.csv)和[按触发轮分层的结果](../evidence/hybrid-recovery/windows.csv)。
- **成本**　e 的全部组中，检测累计耗时的中位数为 5.78 ms。触发组的换位和还原中位数分别为 0.15 和 3.36 ms，触发轮结束到再完成两轮的中位数为 228.77 ms。单次换位很短，但大部分已触发的组仍然慢。各项包含等待，最慢 rank 和统计样本也可不同，不能把这几项相加解释整组退步的 37.80 ms。
- **次序**　[48 对相邻记录](../evidence/hybrid-recovery/pairs.csv)中 e 赢 18 对。按[先后次序](../evidence/hybrid-recovery/order.csv)事后拆分，F 先跑时 e 赢 14/24，配对差 F − e 的中位数为 +9.81 ms。e 先跑时只赢 4/24，差值为 −65.99 ms。所有配对差的中位数为 −22.33 ms，与两个总体中位数之差计算方法不同。两种次序各有 24 对，前后组可能共享运行状态。次序相关性值得复验，尚不能归因于缓存或宿主负载。
- **稳定性**　12 个作业里 e 的中位数改善 6 个，P90 改善 3 个。按作业整批逐一剔除，节省比例 `1 − e/F` 的中位耗时项从 −15.61% 到 +0.72%，P90 项从 −2.43% 到 −1.07%。最后四个作业中 e 的 16 组全部触发，前八个作业仅 11/32。所有数据都保留，组与组之间不能视作独立抽样。见[作业敏感性](../evidence/hybrid-recovery/effects.csv)和[逐组记录](../evidence/hybrid-recovery/groups.csv)。

**一组可手算的反例**　打开[复测作业 9](../evidence/hybrid-recovery/repeat/raw/9.csv)的第一组，对四行 `rank` 的最后六列逐列取最大值并换成毫秒，得到 89.08、129.96、119.10、142.83、134.57、133.08。第 3 轮后换位，后两轮仍超过 100 ms。`map` 的三段依次给出 A、对内换位、还原 A。组总时间取四个 rank 的第一个计时字段的最大值，即 749.18 ms。

## 先筛选，再复测

![各策略的触发后恢复情况和六次求解的总耗时](../evidence/hybrid-recovery/recovery.png)

上图第一部分只看初筛触发子集，第二部分按全组对照。初筛和第二批各有 16 个 MPI 作业，每作业八组，四种策略各两组。每四个作业打乱一次 Williams 顺序的策略与行顺序，每作业后四组镜像排列，平衡位置和各半段的相邻组合。每作业开始另热身一组 F，不纳入统计。

| 阶段 | 同批策略 | 选择理由 |
|---|---|---|
| screen | M 在线监测后不动作、S 原地重绑再还原、B 循环平移各 rank 一对 CPU、E 对内交换线程所在 CPU | 首次超限即触发。以 M 为参照，B、E 中选 E。E 的中位数和 P90 为 475.96、638.28 ms。S 也比 M 快，单看换位前后会高估收益 |
| confirm | F、M、E、e | 以 F 为参照。E 的 P90 下降 6.01%，中位耗时增加 6.93%。e 的中位耗时 435.88 → 425.90 ms，P90 为 656.71 → 637.70 ms。选 e 进入复测 |
| repeat | F、e | 新启动 12 个作业，采用 FeeFeFFe 或 eFFeFeeF 各六次，固定候选后不再调参。结果见上表 |

选型规则先计算候选的中位耗时和 P90 分别相对同批参照的比值，再选两个比值中较大者最小的候选。平局按代号排序。若初筛选中 B，第二批将改用 B 和 b，b 表示连慢两轮才平移。进入复测仅代表获得测试机会。参照组在不同批次也明显变动，加速比仅在同批内计算。[汇总表](../evidence/hybrid-recovery/summary.csv)的分位数按 `(n−1)p` 线性插值，F 的在线触发数恒为 0，离线判断看 `natural.csv`。

## 代码、计时和边界

1. [hybrid_recovery.cpp](../tools/hybrid_recovery.cpp) 的 `Monitor` 仅在第 1～4 轮末检测，保留两轮随访。用 `MPI_Allreduce(MPI_MAX)` 对四个 rank 的本轮求解耗时做决定，第一次命中后停止检测。F 也保留本地读钟和轮间屏障，所有逐轮耗时在计时结束后收集。
2. [placement.hpp](../tools/placement.hpp) 由两个诊断驱动共用。A 固定为 (0,2)、(4,6)、(8,10)、(12,14)，每对前者为 OpenMP 主线程。验证线程身份、实际 CPU、单 CPU 掩码和全局排列。调整只改变线程所在的 Linux 逻辑 CPU，通信邻居、行分区和调用 MPI 的线程身份不变。
3. 同步起跑后，每个 rank 单独用 `MPI_Wtime` 计到还原后的终止屏障返回，取四个总时间的最大值。六次求解、轮间同步、检测、换绑、校验换绑和还原的成本都计入。分阶段时间单独取最大值。`post2_ms` 从触发轮结束计到其后第 2 轮求解结束，含该次决策和换位，排除组末还原。初始化、初始位置检查、计时后的核验与结果汇集在主计时外。
4. 求解前一次准备六份相同的双缓冲场，保存所有结果以便组后逐点核对。六次独立求解不等同于连续推进 576 步。六份场约占 385 MiB，内存访问顺序与此前复用单个场的试验不同。`adaptive-block8` 内部仍用第 8、24 步反馈和原移交上限。没有在每次 96 步求解内部换位。
5. 本机为 WSL2 Ubuntu 24.04、Ryzen 9 8945HX、Windows 平衡模式，GCC 13.3、Open MPI 4.1.6，Release `-O3 -DNDEBUG -ffp-contract=off`，显式 SIMD 关闭。启动脚本使用 `taskset`、显式 `OMP_PLACES`、`OMP_PROC_BIND=close`、`OMP_DYNAMIC=false` 和 `GOMP_SPINCOUNT=300000`。启动前采样 0.5 秒，目标 CPU 平均忙碌率 ≤5%、最大 ≤25%、无换页才启动。44 个作业实测两项上限 约 2.74%、14.04%，换页数为 0。这个筛查无法保证启动后的宿主负载恒定。本轮未采集 PMU、宿主频率或抢占事件。

## 离线回放和现场重跑

在项目根目录操作。[数据目录](../evidence/hybrid-recovery)中各阶段的 `jobs.json` 是顺序表，`environment.txt` 给出编译、链接和二进制标识，`raw/load.csv` 是作业负载。离线重算用 Python 3.12 标准库。画图另需 Matplotlib，跨版本字形可能不同。

```bash
d=evidence/hybrid-recovery
out=build-hybrid/recovery-replay
python3 -B scripts/recovery_report.py "$d" "$out"
python3 -B tests/recovery_records.py -v
~/.venvs/science/bin/python -B scripts/recovery_plot.py "$out" "$out/recovery.png"
for f in "$d"/*.csv "$d"/*.png; do cmp "$f" "$out/$(basename "$f")" || break; done
```

现场实验用 Linux、GCC/libgomp、Open MPI、Ninja、Git 和 taskset。共用的 `front` 选择器要求至少 16 组可见 CPU，每组选择一个逻辑 CPU，实际使用前 8 组。正式采集前先跑下面的正确性检查。

```bash
cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build build-hybrid -j 4
ctest --test-dir build-hybrid --no-tests=error --output-on-failure
python3 -B tests/recovery_live.py build-hybrid
python3 -B scripts/position_check.py build-hybrid
```

采集时避开其他基准和构建任务。`--power` 只记录实际电源模式，按本机情况填写。以下命令使用新目录，重新筛选可能选出不同候选。

```bash
(
  set -e
  trial=$(mktemp -d build-hybrid/recovery.XXXXXX)
  echo "$trial"
  python3 -B scripts/recovery_run.py build-hybrid "$trial" screen --power 'Windows Balanced'
  choice=$(python3 -B scripts/recovery_report.py "$trial" --select-after screen)
  python3 -B scripts/recovery_run.py build-hybrid "$trial" confirm --choice "$choice" --power 'Windows Balanced'
  choice=$(python3 -B scripts/recovery_report.py "$trial" --select-after confirm)
  python3 -B scripts/recovery_run.py build-hybrid "$trial" repeat --choice "$choice" --power 'Windows Balanced'
  python3 -B scripts/recovery_report.py "$trial" "$trial"
  ~/.venvs/science/bin/python -B scripts/recovery_plot.py "$trial" "$trial/recovery.png"
)
```

复测脚本初版将配对顺序中的 A 占位符直接传给了实验驱动，参数校验在计时前拒绝了该次启动。修正为 F 并通过四种候选的配对平衡测试后，重新启动全部 12 个复测作业。归档只有完成校验的三个批次，使用同一二进制文件。

## 验收证据

- 44 个作业 × 8 组 × 6 次，正式求解共 2,112 次，另有 264 次热身。每次都与串行全场比对第 96、95 步。全部正式结果两层最大绝对差均为 0。用 NumPy 独立复算三批共十组策略分位数和所有恢复计数，结果一致。
- [现场测试](../tests/recovery_live.py)在非整除的 4094 × 513 内点网格上，将阈值设为 0 和 60000 ms，检查强制首轮触发、第二轮触发和无触发路径，包含原地重绑和还原。每种构建 84 次求解。[离线测试](../tests/recovery_records.py)覆盖阈值等号、触发截止、执行顺序、表格回放和八种损坏记录。
- [独立正弦模态](../tests/wave_fields.cpp)在 A～H 八种固定布局上检查两层。每轴 2048 个区间，`r=0.125`，每步理论放大因子为 `1 − 8r sin²(π/(2N))`。第 96、95 步最大误差均为 2.66×10⁻¹⁵，限值为 10⁻¹²。另有小网格[连续解收敛表](../evidence/convergence.csv)逐字节匹配，末级观测阶为 2.00016。小网格用来检验收敛性，大网格用来覆盖八步分块。
- [验证日志](../evidence/hybrid-recovery/validation.log)保留首轮和复跑记录。Release 与启用 SIMD 的 Release 首次各有一项 `hybrid_reference` 在多套构建同时回归时超过 240 秒，分别为 89/90 和 120/121。在原构建和原时限下用 `ctest --test-dir build-hybrid -R '^hybrid_reference$' -V` 和相应 SIMD 目录各复跑通过，每套逐点核验 129 个场，最大绝对差为 9.71×10⁻¹⁵，拒绝 17 个不稳定时间步。合计覆盖 90/90 和 121/121。单独复现时建议依次运行各套完整回归。
- [Debug 构建方法](hybrid-budget.md)沿用 ASan 与 UBSan，混合并行 64/64 通过。MPI 下关闭泄漏检测，未运行 ThreadSanitizer。`git archive 2bd4100` 干净快照重新编译后通过 18 项专项测试、两种阈值的现场测试和八布局检查。七张 CSV 表及一张图在本机逐字节复现。
