# 独立启动 MPI 后，动态换位还能改善慢轮吗？

**2026-12-26 · H49、H50**　独立启动的 64 对样本里，动态换位策略 e 的 P90 比固定布局 F 低 **14.54%**。复用进程时 P90 高 **1.62%**。两种方式的中位耗时改善均不到 1%。本轮保留 F 为基线，不把 e 加入默认求解路径。

**后续实验**　[H51～H52 组间热身成本](hybrid-warmup.md)关闭动态换位，在独立启动与复用进程两种条件下分别控制是否追加一整组热身。

## 主实验

每次计时包含六次独立求解、检测、同步、换位及还原，单位 ms，保留所有未触发组。`P90` 表示 90% 分位数。

| 启动方式 | 每侧组数 | F → e 中位数 | F → e P90 | e 更快 | e 实际换位 |
|---|---:|---:|---:|---:|---:|
| 独立 MPI 作业 | 64 | 431.77 → 429.08 | 625.80 → 534.81 | 34/64 | 9/64 |
| 同一作业复用进程 | 64 | 429.43 → 427.88 | 600.03 → 609.78 | 33/64 | 11/64 |

![独立作业和复用进程的耗时、先后顺序以及前一组影响](../evidence/hybrid-isolation/isolation.png)

**先后顺序**　只比较同一启动方式内相邻成对的 F 和 e。以下差值均按每对 F 耗时减 e 耗时后取中位数，正值表示 e 较快。

| 启动方式 | F 先跑时 e 赢 | F 先跑差值 | e 先跑时 e 赢 | e 先跑差值 | 顺序差 |
|---|---:|---:|---:|---:|---:|
| 独立启动 | 15/32 | −1.61 ms | 19/32 | +5.78 ms | −7.39 ms |
| 复用进程 | 18/32 | +2.82 ms | 15/32 | −2.07 ms | +4.89 ms |

上轮同一作业下的强烈顺序差没有稳定复现。本轮拆成独立作业后，e 在先跑时赢得更多，方向与复用时相反。具体配对见[每对记录](../evidence/hybrid-isolation/pairs.csv)和[分顺序统计](../evidence/hybrid-isolation/order.csv)。

**上一组的末轮是否慢**　将前组第 6 轮超过 100 ms 记为慢，观察本组首轮，此时本组还没有作出换位决定。

| 启动方式 | 前组末轮 ≤100 ms 时首轮慢 | 前组末轮 >100 ms 时首轮慢 | 首轮中位数变化 | 本组总耗时中位数变化 |
|---|---:|---:|---:|---:|
| 独立启动 | 10/86（11.6%） | 4/26（15.4%） | 73.60 → 75.35 ms | 431.78 → 433.26 ms |
| 复用进程 | 5/91（5.5%） | 6/21（28.6%） | 71.08 → 80.03 ms | 424.02 → 510.35 ms |

复用进程下，上一组末轮慢与本组开头慢的关联更明显。只看前后策略平衡的配对边界，复用时首轮慢的比例为 4/38 → 2/10，独立时为 2/35 → 2/13，样本较少。详见[状态统计](../evidence/hybrid-isolation/state.csv)。从这些计时无法判定持续偏慢由宿主调度、频率、内存或缓存中的哪一项引起。

## 慢轮延续与换位的关系

**先区分“选择了 e”和“真正执行了换位”。** 复用作业里，有 6 次出现前组末轮与本组首轮都慢。对照 [groups.csv](../evidence/hybrid-isolation/groups.csv) 的 `prior_hit`，仅 1 次前组真的换过位置。其余 5 次里有 2 次前组是 F，另 3 次前组选了 e 但没有触发。以[第 27 号作业](../evidence/hybrid-isolation/raw/27.csv)为例，第 2、3 组都是 F，前组末轮 130.64 ms，本组首轮 115.44 ms。这说明换位以外的因素足以使慢轮延续。

**固定后续策略，主动改变前组。** 主实验中，[复用进程、当前 F 的 12 个 e→F 边界](../evidence/hybrid-isolation/transition.csv)仅有 2 次前组实际换位。另做的零阈值专项使前组 24 次 e 都完成换位和还原，每次之后只测 F，并与前组也是 F 的样本配对。

| 前组处理 | 后续 F 样本 | 后续 F 首轮中位数 | 后续 F 总耗时中位数 | 后续 F 总耗时 P90 |
|---|---:|---:|---:|---:|
| 保持 F | 24 | 72.45 | 484.26 | 715.99 |
| 强制 e 后还原 | 24 | 78.63 | 538.89 | 675.00 |

按[24 对相邻对照](../evidence/hybrid-isolation/probe_pairs.csv)逐对计算，强制 e 后的 F 有 15 对更慢，首轮和整组耗时分别多 1.94、6.33 ms（配对差的中位数）。逐一剔除完整作业后，整组仍多 3.87～10.50 ms。表格中的两列总体中位数相减会得到 54.63 ms，两种算法统计的量不同。P90 反而降低，且这批每侧只有 24 组，不能推断换位必然加剧长尾。

## 能否据此采用动态换位

- **先看触发前。** 独立作业的首轮 P90 为 F 103.68、e 101.40 ms。对 F 离线回放相同的双慢规则，两侧均有 9/64 组符合条件，其中在第 2 轮就符合的分别为 4、7 组。随后两轮都回到 ≤100 ms 的为 2/9 和 5/9。触发时点与外部运行状态未被完全匹配，样本很少。见[条件与恢复计数](../evidence/hybrid-isolation/eligibility.csv)。独立作业 e 的在线检测耗时中位数为 3.32 ms，触发组换位与还原分别为 0.16 和 2.85 ms，分项可能取自不同进程，不能直接相加。
- **看分批结果。** [分区组对照](../evidence/hybrid-isolation/blocks.csv)中，独立作业的中位数在 8/16 个区组改善，P90 在 10/16 个区组改善。依次去掉一个区组，独立作业 P90 节省 9.61%～16.27%。独立与复用的顺序差始终一负一正。见[剔除统计](../evidence/hybrid-isolation/contrast.csv)。
- **评估长尾的不确定性。** 以完整区组为单位有放回抽取 16 个区组，两个策略和两种启动方式用同一批抽样编号，保留区组内配对。固定种子 4950 重复 4,000 次。[重采样结果](../evidence/hybrid-isolation/sensitivity.csv)中，独立作业 P90 节省率的第 2.5～97.5 百分位为 −8.17%～+23.42%，复用时为 −17.06%～+13.42%。两者均包含零。区组数有限，也可能有时段相关性，这里只作为稳定性检查。
- **核查采集中断。** 第 8 个区组第一次运行到第 5 个作业后采集中断，前 7 个完整区组保留。确认二进制、拓扑、编译和电源配置一致后，从第 8 个区组起整组重跑。正式记录第 63 和 64 号作业间隔 179.67 秒，没有跨间隔构造配对。该次中断前第 8 区组的 5 个作业保留在本机 `build-hybrid/h49/experiment/raw/64.csv`～`68.csv`，不参与统计。分别复算 1～7 和 8～16 区组，独立作业 P90 节省 3.66%、19.06%，复用时节省 4.38%、−7.56%。[日志](../evidence/hybrid-isolation/validation.log)列出分段结果。

**工程判断**　若业务在同一 MPI 作业内连续求解，不能拿独立启动的 14.54% 预测收益。复用进程时，前一组末轮的实际速度比是否配置 e 更值得记录。若继续定位，优先比较复用进程时“直接接下一组”和“中间补一次同等热身”，保持数值内核和配对不变，以分辨两种启动方式中额外热身的影响。

## 如何分开看先后顺序和前一组的状态

[H47～H48](hybrid-recovery.md) 的复测里，固定先跑时换位赢 14/24 对，换位先跑时仅赢 4/24 对。本轮固定两种策略，不再筛选新参数。

- **F** 令所有线程始终留在原位。**e** 在前四次求解中首次连续两次超过 100 ms 时，交换每个 rank 内主线程和工作线程所在的 CPU，在组末还原。每组至多一次。只有 e 做在线检测，两者都读本地时钟。
- 每组连续求解六个相同初值的独立温度场，每个场 2048² 内点、96 步、4 个 MPI 进程 × 每进程 2 个 OpenMP 线程。固定 `adaptive-block8`、第 8 和 24 步反馈以及原行移交上限。没有修改热传导方程、分区、MPI 通信邻居或数值内核。
- **独立启动 fresh** 为每一组单独执行一次 `mpirun`，退出后再启动下一组。**复用进程 shared** 用一次 `mpirun` 连跑八组。每个作业均先用 F 热身一组。每次正式计时前重置六份双缓冲温度场，并确认回到初始布局。
- 同步起跑后，每个进程用 `MPI_Wtime` 测到组末还原和最终屏障结束。取四个进程整组用时的最大值。检测、换绑与还原、轮间同步都计时，启动、热身、重置、组后汇集与验算不计时。每组还记录每次求解的最大进程耗时。首轮在本组首次在线决策前已完成，适合观察进入本组时的状态。独立作业还多了重启、启动负载筛查与热身，不能把两种方式的差额全算给进程内缓存。
- [启动脚本](../scripts/isolation_run.py)将 Fe 或 eF 连缀四次，穷举 16 种序列。每个区组把同一序列分别用于两种启动方式，各有 8 个区组先跑独立或先跑复用。每种方式各有 64 对，其中一半 F 先跑。每四个连续区组在每处配对边界都覆盖 FF、Fe、eF、ee 各一次。脚本使用固定随机种子 4950，所有作业串行启动。
- 若只比较每对的后半组，F 的前组只能是 e，e 的前组只能是 F。因此[前组策略对照](../evidence/hybrid-isolation/transition.csv)只看第 2→3、4→5、6→7 组。固定当前策略后，每种前序有 12 个样本。另用上一组第六次求解是否超过 100 ms 作为实际状态标签，比较本组首轮慢的次数，分别列出全部 112 个组间衔接和 48 个配对边界。两种口径都不跨区组或跨启动方式拼接。
- [专项对照](../evidence/hybrid-isolation/probe.csv)另启 12 个作业，将阈值置零，令 e 在第二轮后必定换位。每个作业四对，前组按 FeeF 或 eFFe 排列，每个前组后都跟一个固定 F。只比较这些后续 F，每类 24 组，先后顺序平衡。该对照包含前组监测、换位及还原的整体影响，不能单独识别某个系统调用的成本。它不参与 100 ms 策略的性能排名。
- 分位数按 `(n−1)p` 插值。对照节省率为 `1−耗时(e)/耗时(F)`，中位数与 P90 分别计算。配对差定义为 `F−e`，正值表示 e 更快。顺序差定义为 F 先跑的配对差中位数减 e 先跑的配对差中位数。每次剔除一个完整区组，两个启动方式总是删去相同区组。专项对照按整个作业剔除。这些范围只描述样本敏感性。

## 复现与检查

使用本机 WSL2 Ubuntu 24.04、Ryzen 9 8945HX、Windows 平衡模式、GCC 13.3、Open MPI 4.1.6。Release 为 `-O3 -DNDEBUG -ffp-contract=off`，显式 SIMD 关闭。`front` 固定逻辑 CPU 0、2、4、6、8、10、12、14，`taskset` 与显式 `OMP_PLACES` 绑定，`OMP_PROC_BIND=close`、`OMP_DYNAMIC=false`、`GOMP_SPINCOUNT=300000`。每次启动前采样 0.5 秒，要求目标 CPU 平均忙碌率 ≤5%、最高 ≤25%、无换页。这个条件只约束启动前。物理核心频率、宿主调度和缓存命中率均未测量。

离线回放只需 Python 3.12 标准库，绘图另用 Matplotlib。进入项目根目录执行以下命令。同一绘图环境下表格与图片可逐字节对照。

```bash
data=evidence/hybrid-isolation
out=build-hybrid/isolation-replay
python3 -B scripts/isolation_report.py "$data" "$out"
python3 -B tests/isolation_records.py -v
~/.venvs/science/bin/python -B scripts/isolation_plot.py "$out" "$out/isolation.png"
for f in "$data"/*.csv "$data"/*.png; do cmp "$f" "$out/$(basename "$f")" || break; done
```

现场复测使用单机 Linux、GCC/libgomp、Open MPI、Ninja、Git 及 taskset。共用拓扑检查要求至少 16 组可见 CPU。先检验数值，再在空闲环境切换到新目录采集，`--power` 填实际电源模式。脚本只记录该参数，不修改电源设置。

```bash
(
  set -e
  cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
    -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
  cmake --build build-hybrid -j 4
  ctest --test-dir build-hybrid -R 'hybrid_(isolation_records|recovery_records|position_.*|adaptive-block8_verify)$' --no-tests=error --output-on-failure
  python3 -B tests/recovery_live.py build-hybrid
  python3 -B scripts/position_check.py build-hybrid
  trial=$(mktemp -d build-hybrid/isolation.XXXXXX)
  echo "$trial"
  python3 -B scripts/isolation_run.py build-hybrid "$trial" --power 'Windows Balanced'
  python3 -B scripts/isolation_run.py build-hybrid "$trial/probe" --probe --power 'Windows Balanced'
  python3 -B scripts/isolation_report.py "$trial" "$trial"
  ~/.venvs/science/bin/python -B scripts/isolation_plot.py "$trial" "$trial/isolation.png"
)
```

[原始记录](../evidence/hybrid-isolation)按 `jobs.json` 中的作业号排序，每个作业一个 `raw/<编号>.csv`，启动时间与负载见 `raw/load.csv`。专项数据独立放在 `probe/`。`groups.csv` 的 `position` 表示八组中的位置，`slot` 表示本作业内的位置。`previous` 只回看本作业内的上一正式组，`prior` 回看该区组中同一启动方式的上一正式组。`prior_hit` 为实际触发轮次，0 表示未触发。没有上一组时留空。

## 数值与工程验收

- **串并行对照**　主实验 144 个 MPI 作业、256 组、1,536 次正式求解，专项 12 个作业、96 组、576 次正式求解。2,112 次全部逐点核对第 96、95 步，两个时间层相对串行的最大绝对差均为 0。另有 936 次热身不计入性能数据。独立用 NumPy 复算了原始记录里的分位数、先后顺序、前组状态和专项对照。
- **独立数值基准**　八种布局用 N=2048 个区间的[离散正弦模态](../tests/wave_fields.cpp)验证两层，理论放大因子为 `1 − 8r sin²(π/(2N))`，`r=0.125`，最大误差 2.66×10⁻¹⁵，判据 10⁻¹²。另有小网格[连续解析解收敛表](../evidence/convergence.csv)与串行一致，末级观测阶 2.00016。
- **工程复核**　[测试日志](../evidence/hybrid-isolation/validation.log)中严格警告 Release 为 91/91，启用 SIMD 的 Release 以及 Debug ASan + UBSan 各跑 7 项相关测试，均通过。三套构建还分别在非整除的 4094 × 513 内点网格上检查 84 次求解，覆盖强制触发和无触发路径。MPI 下关闭泄漏检测，未运行 ThreadSanitizer。干净快照 `git archive 30c2098` 重新编译后通过 13 项专项测试和两套现场检查，12 张表和一幅图逐字节复现。
