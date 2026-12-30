# 追加一整组热身能缩短连续求解时间吗？

**2026-12-26 · H51、H52**　固定八步分块内核、CPU 集合及线程位置，按相同顺序对照直接执行与追加六次热身求解。**不把整组热身加进连续求解路径。** 复用 MPI 进程时，正式组 P90 减少 26.44 ms，但计入热身求解的 P90 由 528.02 增至 1058.25 ms。独立与复用两种启动方式一共 80 对，即使剔除热身后的核验和重置成本，也没有一对靠热身节省求解总时间。

![直接执行和追加热身在三种计时范围下的中位数、P90 以及首轮表现](../evidence/hybrid-warmup/warmup.png)

**后续实验**　[H53～H54 批量求解](hybrid-batch.md)提前生成串行参考解，将启动器和结果汇集纳入计时，对照每次启动处理 1、2、6 个不同初值。

## 实测结果

每行 40 个正式组，每组完成相同的六次求解。耗时单位为 ms，单元格依次给出中位数和 P90。

| 启动与处理 | 只计正式组 | 计入热身求解 | 含组间核验和重置的完整窗口 | 正式组首轮超过 100 ms |
|---|---:|---:|---:|---:|
| 复用进程，直接执行 | 421.78 / 528.02 | 421.78 / 528.02 | 421.78 / 528.02 | 3/40 |
| 复用进程，追加热身 | 425.49 / 501.58 | 862.29 / 1058.25 | 1027.55 / 1230.23 | 1/40 |
| 独立启动，直接执行 | 420.42 / 546.89 | 420.42 / 546.89 | 420.42 / 546.89 | 2/40 |
| 独立启动，追加热身 | 425.24 / 607.21 | 874.27 / 1145.39 | 1033.50 / 1309.71 | 4/40 |

**热身对正式组的影响。** 复用进程时，中位数增加 0.88%，P90 降低 5.01%。20 个区组中 13 个的 P90 改善，逐一去掉一个区组后，节省率仍在 3.02%～8.48% 之间。独立启动时，中位数增加 1.15%，P90 增加 11.03%，逐一去掉一个区组后 P90 仍增加 5.31%～22.02%。每个区组内每侧仅两个样本，区组胜数只用于描述方向。完整分布见[汇总](../evidence/hybrid-warmup/summary.csv)和[敏感性分析](../evidence/hybrid-warmup/effects.csv)。

**计入成本。** [相邻配对](../evidence/hybrid-warmup/pairs.csv)中，复用进程的正式组热身后有 21/40 对变快。计入额外求解后，配对耗时增加的中位数为 430.86 ms，计入完整窗口则增加 594.17 ms。独立启动的对应数字为 16/40、454.54 和 608.92 ms。两种启动方式下，分别按 D 先跑或 W 先跑拆分，计入额外求解后仍然全部退步。配对差的中位数与两个总体中位数之差不必相同。见[分顺序结果](../evidence/hybrid-warmup/order.csv)。

**热身和重启的区别。** 固定是否热身，比较[同区组、同位置的两种启动方式](../evidence/hybrid-warmup/launch.csv)。直接执行时两侧正式组中位数相差 1.36 ms，追加热身时相差 0.25 ms。这个口径没有算入 MPI 启动。独立启动时从启动到退出的作业总时长中位数为 2462.67 → 3104.10 ms，包含串行参考解和全场校验，不能把它与正式组的差额当作 MPI 的启动时间。

**上轮的慢状态是否消失。** 在复用进程的 60 次相邻正式组衔接中，前一正式组末轮慢的情况只有 5 次，直接执行有 2 次，追加热身有 3 次，后续正式组首轮都没有超过 100 ms。这个样本量不足以确定热身能否打断连续慢轮。详见[前组状态](../evidence/hybrid-warmup/state.csv)。本轮全部使用固定线程位置，不能用它解释上一轮动态换位策略的全部变化。

**可以手算的一对。** [作业 1](../evidence/hybrid-warmup/raw/1.csv) 的顺序为 `PDWTWTD`。前两个正式组分别用 524.03 和 432.50 ms，热身后的正式组少用 91.52 ms。但中间的 W 本身用了 507.03 ms，W 与 T 在同一进程上求和取最大值为 939.53 ms，完整窗口为 1090.67 ms。若只看 T，会把一次总耗时增加的处理判成优化。对应[逐组表](../evidence/hybrid-warmup/targets.csv)的前两行。

## 怎样把热身和启动方式分开

[H49～H50](hybrid-isolation.md) 中，启动独立作业时伴随一整组热身。这里沿用固定布局 F，关闭在线检测和换位，只改变启动方式与是否追加一组。每组连续执行六次独立求解，均从相同初值出发，每次 2048² 内点、96 步，复用六份双缓冲场。没有连续推进 576 步。

| 启动方式 | D 直接执行 | W 追加热身 |
|---|---|---|
| fresh 独立启动 | 每个作业先初始化参数和温度场，然后直接测量 | 每个作业先跑六次热身，再测六次 |
| shared 复用进程 | 一次启动测四个目标组，作业开头先跑共同预备组 P，轮到 D 就直接测 | 保持同一批进程，轮到 W 时在正式组之前多跑六次 |

[计划](../scripts/warmup_run.py)采用 20 个区组，每个区组各跑一遍两种启动方式，目标顺序一致。DWWD 与 WDDW 镜像配对，每四个区组覆盖两种测试顺序和两种启动先后的所有组合，固定种子 5152。一个区组包含 4 个独立作业和 1 个复用作业。每个作业用 `taskset`、显式 `OMP_PLACES` 和单 CPU 掩码核实 0、2、4、6、8、10、12、14 上的 4 MPI × 2 OpenMP。启动前采样 0.5 秒，平均忙碌率不超过 5%、最高不超过 25% 且无换页才启动。使用 WSL2 Ubuntu 24.04、Ryzen 9 8945HX、Windows 平衡模式、GCC 13.3、Open MPI 4.1.6、`OMP_PROC_BIND=close`、`OMP_DYNAMIC=false`、`GOMP_SPINCOUNT=300000`。Release 启用 `-O3 -DNDEBUG -ffp-contract=off`，显式 SIMD 关闭。

**读取一条记录。** [驱动](../tools/hybrid_recovery.cpp)新增 `--explicit-groups`，取消旧驱动未记录的默认热身。`P` 是复用作业的共同预备组，`D` 是直接测量，`WT` 是先热身再测量。每个字母对应一个实际执行并核验的组，所有组的求解策略都为 F。沿用 `adaptive-block8`、第 8 和 24 步反馈以及原分行上限。旧接口仍然按原方法热身。

[原始记录](../evidence/hybrid-warmup/raw)每组 13 行。`span` 行给出组号、角色和各进程的时间窗口，`group`、`map` 记录策略及位置，四条 `rank` 行保留进程总耗时和六次求解用时，六条 `check` 行记录每次求解的两层误差。原始时间单位是秒，汇总表使用毫秒。

- **正式组 target**　每个进程在起始屏障返回后读 `MPI_Wtime`，直到该组结束屏障返回。包括六次求解中的 MPI 通信和同步。按所有进程总耗时的最大值计。
- **含热身的求解时间 compute**　对 W 逐进程相加热身组与正式组的求解时间，再取最大值，即 `max_r(W_r + T_r)`。这样保留求解中的通信与等待，剔除测试框架在两组间做的检查。两个阶段的最慢进程可能不同。
- **完整窗口 span**　从 W 的起始读钟到 T 的结束读钟，在同一进程上直接做差，再取最大值。包括热身后的全场核验、数据重置、位置检查和同步。D 的三种时间相同。三者均排除启动、复用作业的共同 P 和正式组结束后的验算。[负载记录](../evidence/hybrid-warmup/raw/load.csv)中的 `duration` 另计每次作业从启动到退出，复用时覆盖四个目标，不能与单个目标的窗口直接比较。

**如何解读。** P90 按 `(n−1)×0.9` 线性插值。节省率为 `1−W/D`，分别对比每侧全部样本的中位数和 P90。配对差先算同一对 D−W，再取中位数，正数表示热身有利。[敏感性分析](../evidence/hybrid-warmup/effects.csv)每次删去整个区组中的所有样本。独立启动的 D 在 MPI 初始化、线程绑定、场分配和串行参考解计算之后运行，不能等同于机器冷启动。复用路径的 P 也改变了初始状态。重启与复用对照只能说明这两套运行流程的差别，无法单凭墙钟时间定位缓存或频率变化。

## 独立复现

离线重算使用 Python 3.12 标准库，生成图片另用 Matplotlib。在项目根目录执行下列命令，同一环境可直接比较文件。

```bash
data=evidence/hybrid-warmup
out=build-hybrid/warmup-replay
python3 -B scripts/warmup_report.py "$data" "$out"
python3 -B tests/warmup_records.py -v
~/.venvs/science/bin/python -B scripts/warmup_plot.py "$out" "$out/warmup.png"
for file in "$data"/*.csv "$data"/*.png; do cmp "$file" "$out/$(basename "$file")" || break; done
```

现场复现实验用 Linux、GCC/libgomp、Open MPI、Ninja、Git 和 taskset。共用选择器要求至少 16 组可见 CPU，取前八组。先跑验证，停止其他构建和计时任务，再用新目录采集。`--power` 只记录当前电源模式，按本机实际情况填写。

```bash
(
  set -e
  cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DHEAT2D_SIMD=OFF \
    -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
  cmake --build build-hybrid -j 4
  ctest --test-dir build-hybrid -R '^hybrid_(warmup_records|isolation_records|recovery_records|position_.*|adaptive-block8_verify)$' --no-tests=error --output-on-failure
  python3 -B tests/warmup_live.py build-hybrid
  python3 -B tests/recovery_live.py build-hybrid
  python3 -B scripts/position_check.py build-hybrid
  trial=$(mktemp -d build-hybrid/warmup.XXXXXX)
  echo "$trial"
  python3 -B scripts/warmup_run.py build-hybrid "$trial" --power 'Windows Balanced'
  python3 -B scripts/warmup_report.py "$trial" "$trial"
  ~/.venvs/science/bin/python -B scripts/warmup_plot.py "$trial" "$trial/warmup.png"
)
```

## 正确性与复验

- 20 个区组共 100 个 MPI 作业，包含 960 次正式求解、480 次追加热身和 120 次共同预备求解。每次求解结束后比对第 96、95 步的温度场，1,560 次双层逐点最大绝对差均为 0。另用 NumPy 独立核对 260 组 CPU 位置、1,040 条进程计时窗口、分位数、配对差与首轮慢样本数。
- [独立正弦解](../tests/wave_fields.cpp)用每轴 2048 个区间、`r=0.125`、每步理论放大因子 `1 − 8r sin²(π/(2N))`，八种固定布局第 96、95 步的最大误差为 2.66×10⁻¹⁵，小于 10⁻¹²。网格加密的[连续解析解收敛表](../evidence/convergence.csv)与串行一致，末级观测阶为 2.00016。
- [验证日志](../evidence/hybrid-warmup/validation.log)记录严格警告 Release 的 92 项回归，另有 SIMD 与 ASan + UBSan 各 8 项专项。三套构建都在非整除的 4094 × 513 内点网格上检查显式分组和原换位路径，验证 42 次分组求解与 84 次旧模式求解，并拒绝 P、TW、DW 三种错误序列。MPI 下关闭泄漏检测，未运行 ThreadSanitizer。`git archive ad6e3ee` 干净重建通过 14 项专项及现场检查，7 张 CSV 表及图片在本机逐字节复现。
