# front 布局的慢轮跟随谁

**2026-12-26 · H45、H46**　固定 2048² 内点、96 步、4 个 MPI 进程和每进程 2 个 OpenMP 线程。沿用 [H43～H44](hybrid-front.md) 的 `adaptive-block8`、第 8 和 24 步反馈、标准移交上限。每次求解完成 12 个八步块，数值内核和分行算法没有修改。

**判断**　部分连续慢轮更常在相同的 WSL 逻辑 CPU 上延续。换掉 rank 后能看到，换掉主线程也能看到。大量异常到下一轮就消失，无法把慢轮固定归到某个 CPU、rank 或角色。只把进程平移一对 CPU 的布局 B 在初筛中两项都改善，正式复验未稳定复现，继续保留原来的启动配置。

**后续实验**　[H47～H48 慢轮后的自然恢复与干预](hybrid-recovery.md)把检测、换位和还原都放进组计时。原版见 `4828b0c`，共用位置校验现位于 [placement.hpp](../tools/placement.hpp)。

## 先看两段连续慢轮

![移动 rank 和交换主线程后，逐个 CPU 的每行计算时间](../evidence/hybrid-position/traces.png)

每列为一次求解，列头是轮号和布局，最下方是整轮毫秒数。每行固定一个逻辑 CPU，格内数字表示 rank，P 表示主线程，W 表示工作线程。颜色越深，每更新一行所需时间越长。左右两图分别选择各自诊断中最长的连续慢轮，均为第 8 个作业。图中 `8A` 的 A 仅表示初始绑定，每轮布局由列头给出。

- **仅移动进程**。左图 [rotate 8A](../evidence/hybrid-position/rotate/raw/8A.csv) 第 14～22 轮，CPU 10 在 rank 3 和 2 之间换，CPU 14 在 rank 0 和 3 之间换。两个 CPU 上的线程连续 9 轮每行都超过 4 µs。另一个 [cross 3A](../evidence/hybrid-position/cross/raw/3A.csv) 的第 7～12 轮，CPU 10 分别执行 rank 3、0、1、0、2、3 的主线程，行成本为 5.23～5.85 µs。
- **仅交换线程位置**。右图 [flip 8A](../evidence/hybrid-position/flip/raw/8A.csv) 第 4→5 轮，rank 0 留在同一对 CPU。CPU 12 从主线程切到工作线程，行成本均为 4.97 µs。CPU 8 从 rank 3 主线程切到工作线程，4.83 → 4.79 µs。下一轮 CPU 12 已恢复，CPU 8 仍慢。
- **反例**。原始 [static 2A](../evidence/hybrid-position/static/raw/2A.csv) 第 4～12 轮复现 CPU 0、8 的主线程持续偏慢，但同布局 [static 1A](../evidence/hybrid-position/static/raw/1A.csv) 12 轮没有一次超过 100 ms。换位作业里慢点也能出现在其他 CPU。不能由上轮的一串慢轮认定 0、8 永远慢。

## 用全部换位记录检验

用每线程整轮计算时间除以该线程实际更新的总行数，排除 MPI 调用和显式同步等待。4 µs/行是观察高耗时的分析阈值，接近此前正常的 2.5 µs 和异常的 4.8 µs 之间。整轮慢的判据沿用大于 100 ms。两类阈值都不用于丢弃记录。

每个专项有 8 个作业，每作业 24 轮，交替使用两种布局，每种连续保持两轮。每作业 11 次实际换位、12 次保持位置。对换位前的每一个高耗时线程，分别检查下一轮的原 CPU、原 rank 下同一角色、原 rank 任一角色。下表只统计实际换位，样本单位是**换位前的高耗时线程**。原 CPU 和原线程位置都可能再次变慢，列之间有重叠。

| 换位 | 观察范围 | 样本 | 原 CPU 仍慢 | 原 rank 同角色仍慢 | 原 rank 任一角色仍慢 | 两处均未延续 |
|---|---|---:|---:|---:|---:|---:|
| 只移动 rank | 所有换位 | 85 | 20 | 13 | 18 | 59 |
| 只交换主、工作线程 | 所有换位 | 84 | 19 | 10 | 28 | 56 |
| 只移动 rank | 前后整轮均慢 | 18 | 13 | 6 | 8 | 4 |
| 只交换主、工作线程 | 前后整轮均慢 | 22 | 7 | 4 | 11 | 11 |

主、工作线程对换时，原 CPU 和原线程都留在原 rank。任一角色指标检查两个位置，不能和单个位置直接比命中率。双慢子集仅涉及 3 和 5 个有高耗时样本的作业，选择该子集本身就会提高延续率。完整样本中两类专项都只有约四分之一跟随 CPU，多数样本在两处都未延续。

**敏感性**　逐一去掉一个有样本的作业，原 CPU 延续率减原线程延续率，移动 rank 为 +1.49～+10.13 个百分点，交换角色为 +7.89～+13.33 个百分点。阈值改为 3.8、4.2 µs 时，两个专项的汇总方向保持，但 3.8 µs 下移动 rank 的逐批剔除下限降到 −2.86 个百分点。交叉诊断中同时改变两个因素的双慢子集，原 CPU 和原线程分别为 7/18、8/18。`track` 单独从 A 出发只移动 rank 时为 3/11 和 3/11。证据有局限，不能用一段图推定全部慢轮的原因。

[全时段交叉统计](../evidence/hybrid-position/factors.csv) 中主线程和工作线程各 768 个样本，超过 4 µs 的分别为 82、93 个，四个 rank 各 384 个样本，分别为 42、38、45、50 个。不同 CPU 各 192 个样本，超限次数从 11 到 32。结果不支持一直由主线程或偶数 rank 拖慢。位置改变后，页面归属、缓存状态、虚拟 CPU 在宿主侧的运行条件都可能影响计算。这里没有物理核心频率、宿主抢占或内存控制器的直接证据。

## 针对性优化与复测

![八种布局的行成本及分位数](../evidence/hybrid-position/position.png)

将 WSL CPU 固定为四对 (0,2)、(4,6)、(8,10)、(12,14)。A 为原顺序，B、C、D 将 rank 依次循环平移 1、2、3 对。E～H 在 A～D 的基础上各自交换对内两个线程的位置。额外的 I、J 只在偶数、奇数 rank 内交换，用于程序测试。MPI 编号、通信邻居、分区和调用 MPI 的线程身份保持不变。

为检验仅改变 rank 和通信邻居所处的位置能否减轻长尾，在 `screen` 的 8 种布局里，以候选中位数和 P90 各自除以 A 的同项耗时，取两个比值中较大者最小的候选。胜出的是 B，主线程按 rank 顺序从 0、4、8、12 变为 4、8、12、0。以下时间单位为 ms，每格为 A → B。筛选与复测样本分开。

| 测试方式 | 每侧轮数 | 中位耗时 | P90 | 超过 100 ms |
|---|---:|---:|---:|---:|
| 八种布局初筛 | 24 | 79.32 → 72.47 | 96.09 → 94.19 | 2 → 1 |
| 同作业交替 | 96 | 76.01 → 76.68 | 98.43 → 96.95 | 9 → 6 |
| 独立启动并固定布局 | 96 | 75.82 → 89.63 | 116.45 → 116.03 | 22 → 12 |
| 同作业反转起始顺序 | 96 | 80.78 → 74.73 | 96.68 → 99.83 | 7 → 10 |

两次同作业复测合计 192 对，B 胜 103 对。合并后中位耗时 77.66 → 75.05 ms，P90 97.86 → 97.60 ms，超限均为 16 轮。但分开看，两批分别牺牲了中位数和 P90。实际启动时固定布局，B 的中位耗时升高 18.21%，8 对作业中只有 2 对中位数改善，去掉任意一对仍退步。A 和 B 各出现过完整 12 轮连续慢的作业。因此不建议把 B 固化到启动脚本，也没有在求解中自动迁移线程。

## 实验设计与边界

[采集逻辑](../scripts/position_run.py) 保留静态和动态两种方式。独立启动通过 `taskset`、显式 `OMP_PLACES` 和 `OMP_DISPLAY_AFFINITY` 验证每个线程。固定进程下的交叉实验通过 [hybrid_rounds.cpp](../tools/hybrid_rounds.cpp) 在两次求解之间调用 `sched_setaffinity`，求解前后核查线程身份、单 CPU 掩码、`sched_getcpu` 和全局 8 个唯一 CPU。保持位置的对照也重复设置与核查。所有 MPI 调用仍由初始线程执行。换绑、重置、聚合、数值比对放在计时外，冷缓存等后续影响仍可进入求解时间。数据只衡量求解本身，不能据此声称动态迁移的端到端收益。

| 阶段 | 作业 × 正式轮 | 用途 |
|---|---:|---|
| static | 16 × 12 | 原驱动独立启动，8 种布局正反顺序各一批 |
| cross、screen | 各 8 × 24 | 每 8 轮遍历 8 种布局，作业间轮换 Williams 顺序，每个位置和相邻有序组合在组内平衡。前者诊断，后者计时 |
| track | 12 × 24 | 每次 3 轮 A 后跟 3 轮 A、B、E 或 F，每作业四组，轮换先后，仅跟踪各组第 3→4 轮 |
| paired、repeat | 各 12 × 16 | 每批 8 对，使用 ABBABAAB 或将其中 A、B 对调，各重复两次，复测逐批互换起始模式 |
| fixed | 16 × 12 | 8 对完全独立作业，AB 与 BA 平衡 |
| rotate、flip | 各 8 × 24 | 单独移动 rank 或交换角色，比较换位与不换位 |

单机 WSL2 Ubuntu 24.04，Ryzen 9 8945HX，Windows Balanced，GCC 13.3，Open MPI 4.1.6，Release C++17，`-O3 -DNDEBUG -ffp-contract=off`。`OMP_DYNAMIC=false`、`OMP_PROC_BIND=close`、`GOMP_SPINCOUNT=300000`。启动前 0.5 秒目标 CPU 平均忙碌率不超过 5%，单 CPU 不超过 25%，无换页。每作业预热一次，随后每轮从同一初场求解并取各进程用时最大值。诊断有逐线程 PMU、MPI 时间戳和同步等待，正式计时关闭这些探针。原驱动对应 `0a0fe07`，新驱动与证据归档对应 `eb8c2a7`，仅在同版本同阶段内比较性能。

[回放脚本](../scripts/position_report.py) 逐轮验证 192 次 MPI 交换、两次反馈和 12 个八步块的诊断记录。分位数按 (n−1)p 线性插值。`summary.csv` 的连续长度只统计同作业且布局未变的相邻轮次，跨布局慢轮另见 `runs.csv`。`effects.csv` 的节省为 1 − B/A。`transitions.csv` 和 `persistence.csv` 记录前后位置匹配与逐批剔除。复测有批内相关性，逐批剔除用于检查结论是否依赖某一批。

## 编译、回放与重新采集

在项目根目录操作。离线回放只需 Python 3.12 标准库，绘图另需 Matplotlib。完整的原始记录、CPU 列表与编译命令在 [evidence/hybrid-position](../evidence/hybrid-position)。

```bash
d=evidence/hybrid-position
out=build-hybrid/position-replay
python3 -B scripts/position_report.py "$d" "$out"
python3 -B tests/position_records.py -v
~/.venvs/science/bin/python -B scripts/position_plot.py "$out" "$out/position.png" --traces "$out/traces.png"
for f in "$d"/*.csv "$d"/*.png; do cmp "$f" "$out/$(basename "$f")"; done
```

```bash
cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build build-hybrid -j 4
ctest --test-dir build-hybrid --no-tests=error --output-on-failure
python3 -B scripts/position_check.py build-hybrid
```

新测量使用单机 Linux、Open MPI、GCC/libgomp、taskset、Ninja 和 Git。沿用前轮 16 组可见 CPU 的拓扑检查，取前 8 组，图表按本机 CPU 编号绘制。诊断需要 Linux perf_event_open 允许同时读四个线程硬件事件。没有 PMU 可仅回放，或运行 `screen` 和三个不带诊断的复验阶段。`--power` 参数记录实际电源模式。重新筛选可能得出不同候选。下列命令在新驱动上重跑全部阶段。

```bash
(
  set -e
  trial=$(mktemp -d build-hybrid/position.XXXXXX)
  echo "$trial"
  for stage in static cross screen track; do
    python3 -B scripts/position_run.py build-hybrid "$trial" "$stage" --power 'Windows Balanced'
  done
  choice=$(python3 -B scripts/position_report.py "$trial" --select)
  for stage in paired fixed repeat rotate flip; do
    python3 -B scripts/position_run.py build-hybrid "$trial" "$stage" --choice "$choice" --power 'Windows Balanced'
  done
  python3 -B scripts/position_report.py "$trial" "$trial"
)
```

## 数值与工程验收

100 个作业，1,056 轮诊断和 768 轮计时。1,824 轮都逐点检查了当前与上一时间层，相对串行最大绝对差为 0。另有 4,094 × 513 非整除网格的 A～J 逐轮换位检查。每一种 A～H 布局都在 4×2 下用独立正弦解检查时间层。单位方形每边 N=2048 个区间，内部 2047 行，Δt=0.125/N²。每步理论放大因子为 `1 − 8r sin²(π/(2N))`，r=0.125。[双层特征模态](../tests/wave_fields.cpp) 第 96、95 步最大误差均为 2.66×10⁻¹⁵，阈值 1×10⁻¹²。8 份连续解收敛表与[串行基准](../evidence/convergence.csv)相同，末级观测阶 2.00016。收敛表单独验证网格加密，八步大工作集是否被执行由大网格的块计数和诊断轨迹核实。

完整记录见 [validation.log](../evidence/hybrid-position/validation.log)。严格警告 Release、开启 SIMD 的 Release、混合 ASan + UBSan 分开验证。后两种构建分别更换新目录并启用 `HEAT2D_SIMD`、使用[原 Debug 配置](hybrid-budget.md)。关闭 MPI 进程的泄漏检测，未运行 ThreadSanitizer。干净归档重建 17 项专项测试通过，9 张 CSV 表和 2 幅图在本机逐字节复现。
