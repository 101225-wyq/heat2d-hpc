# 六个独立热传导算例需要启动几次 MPI？

**2026-12-26 · H53、H54**　六个任务都已就绪时，在这台 WSL2 主机上优先采用**一次启动、顺序处理六例**。中位总耗时从 7.809 s 降到 3.927 s，缩短 49.71%，吞吐率达到原来的 1.99 倍。启动与退出等费用的下降解释了平均节省时间的 99.18%。原有单例求解器和调度默认值保持不变。

![三种批大小的端到端耗时、吞吐率与各阶段平均成本](../evidence/hybrid-batch/batch.png)

**后续实验**　[H55 初值生成与分发](hybrid-init.md)固定每批六例，分解准备阶段，另用本轮的原始二进制与本地生成版配对复测。

## 实测结果

每个样本是完成同样六个算例的一条队列。总耗时包括进程创建、场的初始化与分发、求解、两层结果汇集、全场核验和进程退出。预先生成串行参考解、启动前的负载采样以及写入实验记录的时间在计时范围之外。

| 批大小 B | 对应 MPI 启动次数 | 队列样本数 | 中位耗时（ms） | P90（ms） | 吞吐率（例/s） | 比逐例启动快的区组 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 6 | 24 | 7808.67 | 8123.50 | 0.768 | 基准 |
| 2 | 3 | 24 | 5416.31 | 5624.22 | 1.108 | 24/24 |
| 6 | 1 | 24 | 3927.18 | 4149.43 | 1.528 | 24/24 |

吞吐率按 6 除以中位总秒数计算。相对 B=1，B=2 的中位数和 P90 分别降低 30.64%、30.77%，B=6 分别降低 49.71%、48.92%。B=6 对 B=2 也在所有 24 个区组中胜出。这是单机、固定长度队列的比较，尚未测量排队等待新任务的延迟、超过六例的批大小或多节点性能。

### 时间省在哪里

下表按每条队列的算术均值分解，单位为 ms。表内分别四舍五入。

| 批大小 | 作业启动与收尾等 | 准备与分发 | 求解 | 双层汇集 | 读取与核验等 | 总计 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4683.08 | 1667.86 | 565.51 | 81.97 | 860.28 | 7858.70 |
| 2 | 2332.97 | 1646.33 | 557.55 | 82.27 | 812.95 | 5432.06 |
| 6 | 781.90 | 1682.94 | 558.32 | 85.86 | 816.05 | 3925.08 |

- 从六次启动改成一次，平均每条队列节省 3933.62 ms。其中作业相关开销少了 3901.18 ms，每少启动一次约节省 780.24 ms。MPI 初始化及线程支持检查这一段，从六次累计 3324.69 ms 降至一次 555.14 ms。
- 内核平均仅少用 7.18 ms，双层汇集多用 3.89 ms。这些小差值不足以判断内核或通信速度发生稳定变化。按记录扣去核验窗口，B=1、2、6 的中位时间分别为 6944.39、4606.51、3128.95 ms，排序保持一致。
- **下一处值得测的是初值准备。** B=6 的准备与分发占平均总时间的 42.88%，求解占 14.22%，双层汇集占 2.19%。准备阶段还没有分出内存分配、逐点三角函数和 `MPI_Scatterv`。下一轮固定 B=6，先给这三项单独计时，再对照各 rank 按全局行号直接生成本地初值的实现，保持每例全场校验。

### 顺序和异常样本

每种候选相对逐例启动都有 12 次先跑、12 次后跑。B=6 先跑时配对节省时间中位数为 3944.75 ms，后跑时为 3939.53 ms。逐个删掉一个完整区组再比较总体中位数，B=6 的节省仍为 3853.79～3909.20 ms，B=2 为 2380.21～2404.50 ms。这是样本敏感性检查，不能当作置信区间。

例如 B=2 在第 12、23 区组分别用时 4305.81、6492.29 ms。相应作业开销为 2223.79、2383.14 ms，仅差约 159 ms。准备与分发则从 1184.27 变为 2279.68 ms，核验从 536.32 变为 1097.58 ms。此处多阶段一起变化，本轮未采集 CPU 频率或内存带宽，无法据此锁定硬件原因。两组数据均保留。

## 对照如何保持工作量一致

[上一次热身对照](hybrid-warmup.md)给每个作业算一次串行参考解，而且一组内保留六份场，最后集中验证。这会让作业数量影响验证工作量，无法直接回答批处理吞吐量问题。这次用[独立驱动](../tools/hybrid_batch.cpp)把六份参考解全部提前生成。三种方案每次都重新生成初值、分配双缓冲、分发、推进、汇集、读回参考并验证，完成一个算例后再做下一个。没有额外热身、动态换位、跨算例场复用或多作业并发。

| 每次启动处理数 B | 六个算例的分组 | 每个区组中本方案启动次数 |
|---:|---|---:|
| 1 | 1 ｜ 2 ｜ 3 ｜ 4 ｜ 5 ｜ 6 | 6 |
| 2 | 1、2 ｜ 3、4 ｜ 5、6 | 3 |
| 6 | 1、2、3、4、5、6 | 1 |

- **物理问题**　每例取 2048 × 2048 个内点，边界恒为零，扩散系数为 1，推进 96 步，`rₓ=rᵧ=1/8`。初值为 `(1+x+y/2) sin(πx) sin(πy)`。编号 `k=1…6` 的算例将内点 `(1+⌊k·nx/7⌋, 1+⌊(7−k)·ny/7⌋)` 的初温改为 `2+k`。这是六次独立的初值问题。改变热点可以发现读错算例、漏掉初值重置等错误。
- **计算环境**　[编译命令和机器信息](../evidence/hybrid-batch/environment.txt)记录 WSL2 Ubuntu 24.04、Ryzen 9 8945HX、Windows 平衡、GCC 13.3 与 Open MPI 4.1.6。Release 使用 `-O3 -DNDEBUG -ffp-contract=off`，关闭显式 SIMD。4 MPI × 2 OpenMP，沿用 `adaptive-block8` 第 8、24 步反馈。按 [front 拓扑](../evidence/hybrid-batch/topology.json)将线程绑定到 0、2、4、6、8、10、12、14，运行前及每次验算后检查线程身份及单 CPU 掩码。
- **运行顺序**　[采集脚本](../scripts/batch_run.py)用种子 5354 打乱三种 B 的全部六种排列，重复四遍。每个区组包含三条队列，每条队列固定以编号 1 到 6 运行。每条队列前采样 0.5 秒，要求八个 CPU 平均忙碌率 ≤5%、单核峰值 ≤25% 且无换页。队列内部连续启动，不再等待安静窗口。每六个区组各批大小出现在每个位置两次。算例编号与队列内的位置绑定，不能用算例 1 和 6 的耗时差推断缓存效果。

## 一条队列从哪里开始计时

Python 在第一次调用 `launch` 之前和每次返回后读取 `CLOCK_MONOTONIC`。区间首尾相接，包含创建 `mpirun`、构建启动命令、等待进程退出和检查绑定输出。区间之外才解析结果、写 CSV。单机同一时钟命名空间内，用 rank 0 的同源单调时钟把区间细分。每个原始时间戳都是整数纳秒，按顺序作差后再换算为毫秒。多节点需另设计时钟对齐方法。

| 表中列名 | 具体包含的工作 |
|---|---|
| `launch_ms` | Python 开始本次启动到 rank 0 进入 `main`，包括启动器和进程创建 |
| `init_ms` | 解析参数、`MPI_Init_thread`、全进程线程支持检查和关闭 OpenMP 动态线程数 |
| `setup_ms` | 单机检查、线程组与绑定核验 |
| `prepare_ms` | 每例构建分区、分配温度场、设置初值、`MPI_Scatterv` 和起始屏障 |
| `solve_ms` | 96 步、Halo 交换、线程同步和结束屏障 |
| `gather_ms` | rank 0 接收两层温度场的两次 `MPI_Gatherv` 和缓冲交换 |
| `check_ms` | 读串行参考、全场比对、释放本例资源和重新核对布局 |
| `finalize_ms` | 最后一次核验结束到 `MPI_Finalize` 返回 |
| `exit_ms` | 输出记录、进程和启动器退出，直至 Python 接收并检查输出 |

[回放器](../scripts/batch_report.py)对每项检查顺序、范围、位置、两层误差和时钟单调性，并要求九个阶段之和逐纳秒等于外部计时。`lifetime_ms` 为 launch、init、setup、finalize、exit 五项之和。它包含启动器与收尾，不能把它全归给 `MPI_Init_thread`。`without_check_ms` 是从原测量扣去校验窗口的算术估计，省略校验后程序的缓存状态和等待行为可能改变。

[原始记录](../evidence/hybrid-batch/raw.csv)按 group、launch、job、case 嵌套，可依次核对[逐算例](../evidence/hybrid-batch/cases.csv)、[逐作业](../evidence/hybrid-batch/jobs.csv)、[逐队列](../evidence/hybrid-batch/groups.csv)、[全体统计](../evidence/hybrid-batch/summary.csv)、[同区组配对](../evidence/hybrid-batch/pairs.csv)和[顺序与敏感性](../evidence/hybrid-batch/effects.csv)。P90 对 `(n−1)×0.9` 处相邻值线性插值。节省时间用 B=1 减去候选，正值表示候选更快。表中各阶段取算术均值以便相加。配对加速比先逐区组相除再取中位数，与两组中位数之比区分开。

## 独立数值复核

[串行推进](../src/solver.cpp)与混合版本共用五点模板，因此另写了 [SciPy DST-I 检查](../tests/batch_modes.py)。零 Dirichlet 边界下，离散 Laplacian 可按两个方向的正弦函数展开。每个模态 (p,q) 的单步放大因子为

```text
g = 1 − 4 rₓ sin²(pπ / (2(nx+1))) − 4 rᵧ sin²(qπ / (2(ny+1)))
Uⁿ = IDST-I( DST-I(U⁰) · gⁿ )
```

这里对内点作二维正交变换，按模态逐项乘，再补零边界。一次计算直接得到第 95、96 步，避开逐步执行 C++ 模板。该检查检验离散方程的实现。网格加密对连续解析解的收敛性另用标准正弦算例检验。

[验证日志](../evidence/hybrid-batch/validation.log)记录以下结果。

- 24 个区组、72 条队列、240 次 MPI 启动、432 次独立求解。第 96、95 步全场与对应串行参考的最大绝对差均为 0。另用 NumPy 逐项复核全部原始时钟、分位数和配对结果。所有队列在采样和运行期间均未发生换页。
- 六个算例的十二个时间层与独立二维 DST-I 结果最大绝对差为 5.77×10⁻¹⁵，阈值 10⁻¹²。另以八种布局检查独立正弦模态，误差不超过 2.67×10⁻¹⁵，[连续解析解末级收敛阶](../evidence/convergence.csv)为 2.00016。
- [现场测试](../tests/batch_live.py)用 4094 × 513 内点的非整除分区，先取第 3、4 例，再跑整批六例。三套构建分别校验 12 个参考层互异、8 次求解双层误差、CPU 和时钟顺序，拒绝三种越界请求以及只改坏或截短第 95 步数据的两种异常。[离线测试](../tests/batch_records.py)另检查合成时间线、平衡顺序、相邻作业重叠与空档、错误绑定、漏例、非有限误差和精确重放。
- 严格警告 Release 93/93 通过。SIMD、ASan + UBSan 各 9/9 专项。MPI 下关闭泄漏检测，未运行 ThreadSanitizer。`git archive c964821` 干净重建 15/15 专项通过。同一字体和软件环境下六张 CSV 表和 PNG 图均逐字节一致。

## 独立复现

### 重放已有测量

从项目根目录执行。表格回放使用 Python 3.10 及以上标准库，绘图需安装 Matplotlib 与中文字体。下面将虚拟环境中的 Python 记作 `py`。

```bash
(
  set -e
  py=~/.venvs/science/bin/python
  d=evidence/hybrid-batch
  out=build-hybrid/replay-batch
  python3 -B scripts/batch_report.py "$d" "$out"
  python3 -B tests/batch_records.py -v
  "$py" -B scripts/batch_plot.py "$out" "$out/batch.png"
  for t in groups jobs cases summary pairs effects; do
    cmp "$d/$t.csv" "$out/$t.csv"
  done
)
```

### 现场采集

沿用 Linux + GCC/libgomp、CMake、Ninja、Open MPI、Git、taskset 和前 8 个物理核。共用的布局脚本要求能看到至少 16 组核。临时二进制参考解约 385 MiB，存放在构建目录中的新临时目录内，在正常结束时清理。现场脚本只向不存在的输出目录写入。运行前确认实际电源模式，`--power` 只用于记录。先完成数值验证，再停止其他测试、编译和高负载应用。

```bash
(
  set -e
  py=~/.venvs/science/bin/python
  b=build-hybrid
  cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DHEAT2D_SIMD=OFF \
    -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
  cmake --build "$b" -j 4
  ctest --test-dir "$b" -R '^hybrid_(batch_records|position_sine|adaptive-block8_verify)$' --no-tests=error --output-on-failure
  python3 -B tests/batch_live.py "$b"
  "$py" -B tests/batch_modes.py "$b"
  trial=$(mktemp -d "$b/batch.XXXXXX")/data
  echo "$trial"
  python3 -B scripts/batch_run.py "$b" "$trial" --power 'Windows Balanced'
  python3 -B scripts/batch_report.py "$trial" "$trial"
  "$py" -B scripts/batch_plot.py "$trial" "$trial/batch.png"
)
```

只调试两例时可单独生成参考解并启动第 3、4 例。`reference` 参数让同一可执行文件在不初始化 MPI 的情况下生成原生双精度文件。单独执行时仍需给每个 rank 分配独立的两个 CPU。

```bash
PYTHONPATH=scripts python3 -B - <<'PY'
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from hybrid import launch
from stability_run import placement

with TemporaryDirectory(dir="build-hybrid") as tmp:
    cmd = ["build-hybrid/hybrid_batch", "2048", "2048", str(Path(tmp)/"refs")]
    run([*cmd, "reference"], check=True)
    print(launch(placement("front"), 4, 2, [*cmd, "3", "2"]))
PY
```
