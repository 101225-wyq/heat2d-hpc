# 切口行完成、屏障等待与两项优化的交互

**结论**　切口行 AVX2 确实缩短了接收返回后的计算段。它对整个时间步的帮助，取决于接收何时完成、另一条线程何时到达，以及后面还要等多久才能发完。优化水平边以后，内侧 MPI 进程更常最后算完切口，原来的两处物理边在等待中的作用发生了变化。本轮仍无法确认两项优化有稳定的额外协同收益。

新增可选 `--exchange direct-balance --poll-rows 16`。它在两项优化同时开启时转移少量独立行。**两批正式计时中位数均改善，P90 点估计也略有改善，P90 的两次区间均覆盖零。** 保留原默认。以下结果限于本机小网格、固定绑核和当前二进制。

![两批无采样耗时和每线程屏障区间分解](../evidence/mixed-cut/comparison.png)

## 无采样性能

257 × 257 节点、96 步、DRNR、4 MPI × 2 OpenMP，保持 direct 通信流程。每批每版 480 次，表中单位为 ms，越小越好。[原始精度](../evidence/mixed-cut/summary.csv) · [配对置信区间](../evidence/mixed-cut/effects.csv)

| 模式 | 切口 AVX2 | 水平边分段 | 首批中位数 | 首批 P90 | 复测中位数 | 复测 P90 |
|---|---|---|---:|---:|---:|---:|
| direct-wide | 关 | 关 | 1.6025 | 2.1983 | 1.5784 | 2.3721 |
| direct-cut | 开 | 关 | 1.5466 | 2.0699 | 1.5417 | 2.2188 |
| direct-face | 关 | 开 | 1.5264 | 2.1304 | 1.5135 | 2.2595 |
| direct-tuned | 开 | 开 | 1.4852 | 2.0575 | 1.4820 | 2.1188 |
| direct-balance，另移交 8 行 | 开 | 开 | **1.4353** | **2.0260** | **1.4116** | **2.0592** |

下表为节省比例，正值表示更快，方括号内为按作业配对的 95% 区间。新候选的增量以 direct-tuned 为分母。与 direct-wide 相比，新候选的总收益还包含另外两项优化。

| 对照 | 中位数节省 | P90 节省 |
|---|---:|---:|
| 首批，balance 对 tuned | +3.36% [−0.52%, 6.08%] | +1.53% [−4.94%, 7.50%] |
| 复测，balance 对 tuned | +4.75% [0.92%, 7.33%] | +2.81% [−3.38%, 7.27%] |
| 首批，balance 对 wide | +10.44% [7.38%, 12.17%] | +7.84% [0.58%, 12.27%] |
| 复测，balance 对 wide | +10.57% [7.36%, 13.03%] | +13.19% [6.03%, 17.62%] |

## 为什么协同收益会变号

对每批的同一分位数，定义交互节省 I = T切口 + T水平边 − T基线 − T同开。它衡量联合节省超过两次单独节省之和的部分。负值只表示低于简单相加的预期。本轮同开仍比任一单开快。第五个候选不进入这个公式。

| 无采样交互节省，µs / 96 步 | 首批 | 复测 |
|---|---:|---:|
| 中位数 | −14.64 [−57.96, 45.93] | −5.21 [−74.29, 64.42] |
| P90 | −55.42 [−207.47, 140.22] | −12.59 [−194.84, 208.66] |

1. **分位数受到慢轮组成影响。** [H84 的 P90 交互](mixed-factor.md)为 +232.06、+13.31 µs。本轮四个区间都覆盖零。复测分三个时间块单独求 P90，交互分别为 +77.08、+81.83、+164.05 µs，合并重算却为 −12.59 µs。原因可以直接从排序理解。每版最慢的 48 次中，wide 在三个块各有 3、33、12 次，cut 为 8、26、14，face 为 8、24、16，tuned 为 10、24、14。全批 P90 选取的排序位置与各块 P90 的加权平均不同。复测去掉任意一块，重算的交互分布在 −73.12～+133.19 µs。[时间块复核](../evidence/mixed-cut/blocks.csv)
2. **更短的切口段未必对应更早的完成时刻。** 首批只开切口 AVX2 后，切口段均值由 0.77 降到 0.55 µs，同步等接收均值却由 4.03 增到 5.33 µs，切口完成相对主线程步首由 14.09 延后到 14.84 µs。复测等接收由 5.38 降到 5.22 µs，完成历时由 15.10 降到 14.93 µs。接收返回前的波动可以覆盖几百纳秒的局部节省。[各阶段](../evidence/mixed-cut/stages.csv)
3. **水平边会改变谁在等待。** 在切口向量化已开启时比较 cut 与 tuned，rank 3 同伴负责上边，每步到达前的工作均值由 9.88、10.07 降至 6.95、7.61 µs。该 rank 主线程晚到比例从 67.8%、73.6% 升到 90.3%、93.1%。rank 0 主线程负责下边，其独立行和轮询均值由 8.92、10.28 降到 7.62、8.55 µs。两个内侧 rank 最后完成切口的比例之和从约 43%、43% 升到 68%、66%（并列可重复计）。据此可以定位等待位置的变化，仍不能判定某个进程是所有慢轮的起因。
4. **少数停顿会影响等待均值。** 首批诊断作业 4 的第 29 次求解，wide 的 rank 3 第 55 步，两个线程的步首相差 5,799.227 µs，而同伴开始后仅用 26.812 µs 到达屏障，切口段仅 0.902 µs。主线程因此早到 5,270.226 µs，占该版这一批全部主线程早到时间的 58.7%。相邻第 31 次求解关闭采样的 balance 也耗时 105.317 ms。记录支持存在成段的异常延迟，没有识别出这段时间的宿主调度或硬件原因。[诊断作业](../evidence/mixed-cut/first-probe/records.csv)

这些诊断来自单独运行的稀疏采样，可解释几种机制如何互相抵消。不能把某个采样步和正式计时的 P90 逐一对应，或反推上一轮某个慢轮的原因。不同轮次的程序布局与系统负载也可能改变。

## 切口与屏障分解

每格按首批 / 复测列出两个数，每个数汇总 3,840 个进程步。前三列时间为每个 rank 每个采样步的平均值，最后一列时间为两个线程的平均值，单位均为 µs。切口段与同伴等待重合的部分仅计入同伴早到后、切口尚未完成的区间。[各 rank 明细](../evidence/mixed-cut/timing.csv) · [阶段差值及区间](../evidence/mixed-cut/drivers.csv)

| 模式 | 切口段 | 步首至切口完成 | 切口与同伴等待重合 | 主线程晚到比例 | 每线程屏障历时 |
|---|---:|---:|---:|---:|---:|
| wide | 0.77 / 0.74 | 14.09 / 15.10 | 0.68 / 0.68 | 86.7% / 89.0% | 6.65 / 6.70 |
| cut | 0.55 / 0.53 | 14.84 / 14.93 | 0.49 / 0.48 | 87.8% / 90.6% | 6.02 / 6.37 |
| face | 0.85 / 0.74 | 13.15 / 14.10 | 0.76 / 0.68 | 89.8% / 93.5% | 5.46 / 6.06 |
| tuned | 0.55 / 0.53 | 12.78 / 13.27 | 0.48 / 0.48 | 90.5% / 94.2% | 5.25 / 5.76 |
| balance | 0.55 / 0.60 | 11.99 / 12.31 | 0.41 / 0.48 | 76.4% / 78.5% | 5.42 / 5.09 |

**新候选改变了等待方向。** 相对 tuned，主线程处理独立行及轮询的均值减少 1.82、1.66 µs，同伴到达前的工作增加 1.55、1.65 µs。接收等待均值增加 1.01、0.63 µs，部分抵消了主线程的工作量下降。同伴在主线程开始等接收之前的早到等待减少 2.05、2.09 µs，但主线程反过来等待同伴的时间增加 1.87、0.82 µs。切口完成历时平均缩短 0.79、0.96 µs，两个区间都跨零。

**常规步与长尾的表现不同。** 把每版 80 次采样求解按该次推进总时间排序，中间 60% 的 48 次中，平均每线程屏障历时从 5.06、5.40 降至 4.10、4.26 µs。最慢 10% 的 8 次中反而从 8.08、11.25 升至 19.70、13.65 µs。首批 balance 等待最大的 39 个进程步贡献了 37.0% 的等待总量，tuned 为 18.0%。首批删去任一诊断作业重算平均等待节省，范围为 −0.39～+1.04 µs。全量结果保留所有异常点。[按整次求解分组](../evidence/mixed-cut/tails.csv) · [按采样步分位数](../evidence/mixed-cut/distribution.csv)

**采样扰动**　诊断程序内部开关对照中，五版两批的中位耗时变化范围为 −4.17%～+4.54%，P90 为 −13.47%～+20.69%，20 个单项 95% 区间均含零。开销大小仍不确定。这一比较不含诊断二进制本身的代码布局影响。正式性能仅使用独立的无探针程序。[开关对照](../evidence/mixed-cut/overhead.csv)

## 固定配置与改动范围

[算例定义](../tools/mixed_cases.hpp)沿用单位正方形、每轴 256 区间（257 × 257 节点）、Δt = Δx²/8、96 步。左边恒温 20，右边 Robin 对流系数 2、环境温度 0，下边 Neumann 外法向梯度 4，上边 Robin 对流系数 2、环境温度 10。固定 4 个 MPI 进程，每进程 2 个 OpenMP 线程。按 rank 与线程编号顺序使用 CPU (0,2)、(4,6)、(8,10)、(12,14)。MPI 禁用自动绑定，线程单独设置并检查亲和性，保持 ACTIVE 等待。

[前一轮](mixed-factor.md)把独立行已有 AVX2 的 direct-wide 设为 00。direct-cut 只让切口行内点也用 AVX2，direct-face 只把上下物理边的中段与角点分开，direct-tuned 同时开启。仍由主线程投递通信，处理独立行时每 16 行检查未完成接收，接收完成后更新切口行，再等发送完成，最后进入原来的 OpenMP 屏障。各行写下一时间层，不修改发送缓冲区。

| rank | 物理边所在的线程 | 接收后更新的全局行 | 原主线程 / 同伴独立行 | 新主线程 / 同伴独立行 |
|---|---|---|---:|---:|
| 0 | 主线程处理下边 | 64 | 33 / 31 | 25 / 39 |
| 1 | 无水平边 | 65、128 | 31 / 31 | 23 / 39 |
| 2 | 无水平边 | 129、192 | 31 / 31 | 23 / 39 |
| 3 | 同伴处理上边 | 193 | 31 / 32 | 23 / 40 |

**新候选**　正式对照前的短试跑提示内侧进程主线程常晚到。选择 `direct-balance` 在 tuned 基础上移动一个连续行段。每个线程在推进循环外确定同一分界，转移行数为 min(8, ⌊主线程名义行数 / 4⌋)。本例每次让出 8 行，约占主线程名义行数的四分之一。这是试验参数，未做最优行数搜索。行段只从主线程独立区末尾移给同伴，首部依赖 halo 的一行始终留给主线程。改变两线程相同的分界，避免漏算或重算。切口和物理边的线程归属、MPI 请求、轮询行间隔与屏障代码不变。

rank 0 的主线程从 33 条独立行变为 25 条。原版若第 16 行后接收仍未完成，第 32 行后还可检查一次。候选最多检查一次，其他 rank 仍最多一次。**此次变化合并了工作量与轮询机会的影响。** 测量中包含 MPI_Test 的独立行段，不能把该段变化全归因于减少计算。非双线程队伍沿用 tuned 的分配。无可用 AVX2 时求解入口回退，基准拒绝标注宽向量成绩。单 rank 无须交换。

## 如何从时刻得到等待量

先看[推进循环](../src/mixed_hybrid.cpp)中的 `transfer`、`poll_work`、两个 `MPI_Waitall` 和步末屏障，再对照[稀疏记录](../tools/mixed_cut_probe.hpp)与[回放函数](../scripts/mixed_cut_report.py)中的 `decompose`。每个样本只含同一步、同一 rank 的两个线程。下文将主线程本步开始记为 B，开始等待接收为 H，接收返回为 R，切口更新完成为 E，主线程和同伴分别在 P、W 到达屏障，在 Lₚ、Lᵥ 离开。

- **切口完成时间**为 E−B，含投递、独立行与轮询、等接收、切口行更新。**切口段**为 E−R，内侧 rank 计两行，外侧计一行。不同 rank 的 B 可以不同。跨进程比较谁最晚完成时，直接使用同一单调时钟下的 E。
- 同伴早到后的等待为 max(P−W, 0)。将从 W 到 P 的有效区间依次与截至 H、H 至 R、R 至 E、E 至 P 四段求交，得到 `before_us`、`recv_us`、`exposed_us`、`after_us`。最后一段包含发送完成等待及到达屏障前的少量开销。主线程早到时，单列 `early_us` = max(W−P, 0)。
- 设 C = min(Lₚ,Lᵥ) − max(P,W)，X = |Lₚ−Lᵥ|。每条记录检查 (Lₚ−P) + (Lᵥ−W) = |P−W| + 2C + X，除以二得到图里的每线程历时。C 表示两人到齐到首次退出，X 是两次退出时刻之差。读时钟位于屏障调用外侧，记录包括运行库、调度与读时钟开销。
- 以上是墙钟区间的算术分解。与切口重合的等待并不等于去掉切口后可节省的求解时间。若 E 提前，可能要更久才能发完数据，或者换成另一个线程或 rank 最后结束。各 rank 的等待也会互相重叠。

## 试验与误差控制

[首批环境](../evidence/mixed-cut/first/environment.txt) · [复测环境](../evidence/mixed-cut/repeat/environment.txt) · [作业顺序](../scripts/mixed_cut_run.py) · [基准与采样入口](../tools/mixed_hybrid_bench.cpp)

1. WSL2 Ubuntu 24.04、Ryzen 9 8945HX、GCC 13.3、Open MPI 4.1.6，Release 开启严格警告、O3，关闭浮点收缩。HEAT2D_SIMD 控制早期独立实验，本轮仍使用函数级 AVX2。每作业启动前检查 0.4 秒，八核平均忙占比 ≤5%，单核 ≤25%。这不能排除运行中宿主负载变化。
2. 正式的 `mixed_hybrid_bench` 没有编入稀疏探针。每批 3 个时间块，每块独立启动 20 个作业。每作业五版轮换 8 轮，共 40 次。沿用 H84 位置与相邻次序平衡设计，把原版 direct 所在位置换成新候选。每次先热身 8 步，重新分发同一初值再同步，用 MPI_Wtime 记录 96 步推进，取各进程耗时 MPI_MAX。计时排除启动、分发、汇集和串行校验。每批每版 480 次，慢轮全部保留。[首批计时](../evidence/mixed-cut/first/records.csv) · [复测计时](../evidence/mixed-cut/repeat/records.csv)
3. 每 3 个正式作业后独立启动一个 `mixed_cut_bench`。每批 20 个诊断作业，每版每作业配对 4 次开关。每次启用采样时在 96 步中采 12 步，四个 rank 同相位。每版 8 种起始偏移各出现 10 次，各有 5 次先开、5 次先关。关闭时仍用同一诊断二进制。开启时只有采样步读时钟，使用无逐段累计计时的循环，`test_ns` 是未单独测量的占位零。单机和 Linux 时间命名空间校验后才跨 rank 对齐。首个样本最早起点归零，记录在计时后汇集。[首批时刻](../evidence/mixed-cut/first-probe/steps.csv.gz) · [复测时刻](../evidence/mixed-cut/repeat-probe/steps.csv.gz)
4. 正式分位数用 (n−1)p 位置线性插值。每批按时间块分层，以完整作业为单位有放回抽取 3,000 组，配对重算各版分位数及效应。百分位区间取 2.5% 与 97.5%。诊断按 20 个完整作业配对重采样，分别计算开关代价及各阶段**平均值**的差。区间逐项给出，未做多重比较校正。保持正式作业和采样作业各自的分组，不能逐次配对归因。相邻两批只覆盖本机的短时环境。

## 正确性与复现

- 计时前通过 15 项测试并补跑 8×1，共核对 1×8、2×4、3×2、4×2、4×1、8×1 六种形状与 17 种模式。[双时间层全场、行分配与子域热量测试](../tests/mixed_parallel.cpp)比较 195,960 对双层场，最大差 0。61,200 个热量步单步最大残差 5.14 × 10⁻¹⁵，累计最大 2.39 × 10⁻¹⁴。5,151 个有效块最大残差 3.09 × 10⁻¹⁵。单步与子域阈值均为 10⁻¹²，累计阈值为 10⁻¹¹。
- 五版的[解析解网格收敛](../evidence/mixed/convergence.csv)与[旋转对照](../evidence/mixed-hybrid/rotation-check.csv)与已有基准逐字节相同。最大范数末级收敛阶约 2.00012，旋转最大差 3.55 × 10⁻¹⁵。
- [独立热量收支](../tests/mixed_heat.hpp)按半边和四分之一角点权重积分，以旧场计算向外功率 Q，含恒温反力和受约束角点修正。检查 |Eⁿ⁺¹ − Eⁿ + Δt Qⁿ| 及累计残差。每版在原绑定下对 256 和 1024 区间的 DRNR、RNDR 各查 96 步，合计 1,920 步。目标 DRNR 单步和累计最大残差 7.29 × 10⁻¹⁶、9.71 × 10⁻¹⁶。另从同一初值分别连续推进 1～96 步比较两层。[五版共用热量表](../evidence/mixed-cut/heat.csv) · [复验代码](../tests/mixed_progress_heat.cpp)
- 正式 4,800 次和诊断 1,600 次（含关闭采样的 800 次）均逐次核对第 95、96 步全场，最大差为 0，门槛 10⁻¹²。诊断共采集 38,400 个进程步。[离线测试](../tests/mixed_cut_records.py)还覆盖晚到时点跨越各阶段、反向等待、相位平衡、效应符号、乱序、缺失和非有限数。
- [验证日志](../evidence/mixed-cut/validation.log)记录完整 Release 168/168、开启 HEAT2D_SIMD 和 ASan + UBSan 各 13/13。从本地代码提交 `9d5a482` 导出重建，混合边界 65/65，两个二进制分别与实测版本 SHA256 一致，回放九张表和图片逐字节相同。

### 从存档重算

在仓库根目录使用 Bash 和 Python 3.10 以上版本。数值回放只用标准库。最后的制图命令另需 Matplotlib 和中文字体，可调整解释器路径。跨环境时图像字节可能受字体与版本影响。

```bash
set -eo pipefail
b=build-par
python3 -B tests/mixed_cut_records.py -v
d=evidence/mixed-cut
out="$b/cut-replay"
python3 -B scripts/mixed_cut_report.py "$d" "$out"
for t in summary effects blocks timing stages tails overhead drivers distribution; do
  cmp "$d/$t.csv" "$out/$t.csv"
done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_cut_plot.py "$out" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
echo "Matched 9 CSVs and figure"
```

以下独立检查重算最慢 48 次求解所在的时间块，找出主线程早到时间最长的一条诊断记录。打印顺序为批次、原始采样、早到微秒数和该点占同版全部主线程早到时间的比例。

```bash
python3 -B - <<'PY'
import csv, gzip
from pathlib import Path
d = Path("evidence/mixed-cut")
for phase in ("first", "repeat"):
    with (d/phase/"records.csv").open() as f:
        rows = list(csv.DictReader(f))
    for mode in ("direct-wide","direct-cut","direct-face","direct-tuned","direct-balance"):
        t = sorted((float(r["advance_s"]),int(r["job"])) for r in rows if r["mode"]==mode)
        assert len(t)==480 and t[-49][0]<t[-48][0]
        print(phase,mode,[sum((j-1)//20==i for _,j in t[-48:]) for i in range(3)])
    with gzip.open(d/(phase+"-probe")/"steps.csv.gz","rt") as f:
        events = list(csv.DictReader(f))
    def early(r):
        return max(int(r["peer_arrive_ns"])-int(r["arrive_ns"]),0)
    r = max(events,key=early)
    total = sum(early(e) for e in events if e["mode"]==r["mode"])
    print(phase,r,early(r)/1000,early(r)/total)
PY
```

### 构建与重测

Linux 上使用 GCC、Open MPI、OpenMP、CMake 和 Ninja。实测机器启用 AVX2，以下命令要求原 CPU 编号和拓扑可用，重测期间避免其他重负载。先验证再测量。若本机负载持续超过门槛，脚本会退出。新建目录另跑，保留失败记录。跨机器用上述误差标准判断，时间无需与存档相等。

```bash
set -eo pipefail
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 6
ctest --test-dir "$b" --no-tests=error --output-on-failure -j 12
OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE OMP_PROC_BIND=FALSE \
  mpirun --bind-to none -n 8 "$b/mixed_hybrid_tests"
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=ACTIVE OMP_PROC_BIND=FALSE
for mode in direct-wide direct-cut direct-face direct-tuned direct-balance; do
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" --poll-rows 16 verify > "$b/eigen-$mode.csv"
  cmp evidence/mixed/convergence.csv "$b/eigen-$mode.csv"
  mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$mode" --cpus 0 2 4 6 8 10 12 14 > "$b/heat-$mode.csv"
  cmp evidence/mixed-cut/heat.csv "$b/heat-$mode.csv"
  OMP_WAIT_POLICY=PASSIVE python3 -B tests/mixed_rotation.py "$b" --exchange "$mode" --poll-rows 16 > "$b/rot-$mode.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$b/rot-$mode.csv"
  echo "Matched heat, rotation, eigen $mode"
done
fresh=$(mktemp -d "$b/cut.XXXXXX")
python3 -B scripts/mixed_cut_run.py "$b" "$fresh" first repeat
python3 -B scripts/mixed_cut_report.py "$fresh" "$fresh"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_cut_plot.py "$fresh" "$fresh/comparison.png"
cat "$fresh/summary.csv" "$fresh/effects.csv"
```

**后续实测**　[固定轮询的九组对照](mixed-split.md)消除了 rank 0 的第二次检查机会。内外侧各试 0、4、8 行，独立筛选后锁定 (8, 0)。两批复测未能同时缩短中位耗时与 P90，保留原默认。
