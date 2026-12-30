# 混合并行的缓存局部性与线程分工

**保留默认的 `baseline`。** 在本机 1024² 内点、4 个 MPI 进程 × 每进程 2 个 OpenMP 线程的 768 步复测中，`combined` 在 16 轮里有 15 轮快于默认版。192 步时只赢了 8 轮。长算例值得试用组合方案，短算例和其他尺寸仍需实测。所有时间均为同一台 WSL2 主机的观测，未测跨节点。

这里把[上轮等待实验](hybrid-wait.md)中出现的退步拆成三个问题。改变行归属本身有多贵？把部分行从 MPI 调用线程移走是否减少等待？下一步从刚写过的行开始读，是否能改善缓存复用？

![行分配与线程等待的四项对照](../evidence/hybrid-balance/balance.png)

图 A、B 的比值大于 1 时，分母对应的方案更快。图 C 的正值表示工作线程比主线程在步末等得更久。图 D 每条短线连接同一策略的两批观测。计时和诊断分别运行。

后续的[自适应调度](hybrid-adaptive.md)依据实测负载动态分行，保留本页的固定策略作为对照。

## 先看 1024²、4×2 的实际耗时

每格是同一批 8 次求解的中位数，单位 ms。前两列为[常规计时](../evidence/hybrid-balance/summary.csv)，后两列为看到两批反转后追加的[长算例](../evidence/hybrid-balance/confirm_summary.csv)。改变步数会改变终止时刻，只在同一列比较策略。

| 调度 | 192 步 A | 192 步 B | 768 步 A | 768 步 B |
|---|---:|---:|---:|---:|
| baseline | 59.56 | 70.47 | 211.10 | 271.86 |
| local | 65.27 | 89.21 | 217.16 | 289.26 |
| linear | 59.11 | 92.26 | 211.10 | 247.43 |
| split | 66.50 | 86.74 | 210.37 | 291.23 |
| overlap | 64.32 | 77.05 | 208.82 | 270.33 |
| alternating | 61.07 | 82.11 | 197.14 | 283.68 |
| weighted | 57.80 | 86.04 | 195.70 | 245.54 |
| combined | 61.24 | 77.59 | 194.41 | 253.86 |

**保留两种统计量。** 上表可计算两组中位数的比值。另外，先在同一轮取 `对照耗时 / 候选耗时`，再求 8 个比值的中位数，可减少不同轮次共同变慢的影响。单轮各方案仍按顺序运行，无法排除轮内噪声。下面及图中用第二种口径。[逐项对照表](../evidence/hybrid-balance/effects.csv)同时给出两种比值、同轮比值范围和严格胜出次数。

| 步数 | 对照 / 候选 | A 配对中位比（候选胜出） | B 配对中位比（候选胜出） |
|---:|---|---:|---:|
| 192 | baseline / local | 0.986（1/8） | 0.810（1/8） |
| 192 | local / linear | 0.999（4/8） | 0.978（4/8） |
| 192 | linear / split | 0.928（2/8） | 0.972（3/8） |
| 192 | split / overlap | 1.098（5/8） | 1.144（7/8） |
| 192 | baseline / overlap | 0.993（3/8） | 0.906（3/8） |
| 192 | overlap / weighted | 1.073（7/8） | 0.922（3/8） |
| 192 | baseline / combined | 1.006（5/8） | 0.862（3/8） |
| 768 | baseline / combined | 1.094（8/8） | 1.088（7/8） |
| 768 | overlap / combined | 1.057（5/8） | 1.057（6/8） |

按各组中位耗时算，长算例的组合版相对默认版减少 7.9% 和 6.6%，相对上轮重叠版减少 6.9% 和 6.1%。长算例 B 批有一轮默认版与组合版的比值低至 0.710。只比较加权版和组合版时，配对比为 1.019、0.996，无法确定加入反向扫行还有稳定增益。本次追加测量发生在常规计时之后，不能仅凭长短两组结果断言存在一个步数阈值。

## 退步来自哪里

### 1. 提前计算内行有收益，配套改动也有代价

[上轮原始记录](../evidence/hybrid-wait/ranks.csv)中，1024²、4×2 的 baseline / overlap 按两组中位数计算为 0.874、0.776。按相同 repeat 重新配对为 0.968、1.007，重叠版分别赢了 2/5、3/5。正序第 5 轮两者都超过 110 ms。只看两组中位数会漏掉这种漂移。本轮 A 批的默认版也从第 1 轮 88.95 ms 变到第 5 轮 46.40 ms。未记录宿主机每核频率、抢占和温度，无法把漂移指定给某一项。

[调度实现](../src/mpi_hybrid.hpp)在同一二进制内保留 8 个编译期路径。前四种每步都等两次，后四种保留步末屏障，由线程 0 调用 MPI 并负责两端行。

| 路径 | 相对哪一项调整 | 具体动作 |
|---|---|---|
| baseline | 默认 | `omp for schedule(static)`，主线程交换 Field 的两块存储 |
| local | baseline | 仍用静态循环，改为各线程交换私有指针，离开并行区后修正奇数步的 Field |
| linear | local | 手动均分连续的行区间，显式步末屏障 |
| split | linear | 以 n、1、2、…、n−1 的顺序分配本地 n 行，将两端交给主线程 |
| overlap | split | 移除通信后的屏障，工作线程提前更新内行 |
| alternating | overlap | 奇数编号步反向遍历自己的行区间，每次推进从第 0 步起算，列仍按地址递增 |
| weighted | overlap | 将主线程份额的 1/16 向下取整后移交其他线程，保留两端行 |
| combined | overlap | 同时采用交替扫行和主线程减负 |

在本地 256 行、2 线程时，linear 分配 1～128、129～256。split 分配 256 加 1～127、128～255。前者只有一处线程间相邻行分界，后者有两处且主线程的行号发生跳跃。两种分配的行数相同。192 步时，`linear → split` 在两批中都较慢，`split → overlap` 在两批中都较快。再看 `baseline → local` 也有退步，尤其 B 批。由此能定位到分工和缓冲管理路径上的额外代价。改变指针路径还会改变编译器生成的代码，改变分工会同时改变邻行复用和地址计算。未测缓存行所有权传递，无法确认伪共享或某条指令是根因。各项配对中位比无法通过连乘准确还原总耗时比。

### 2. 同样的行数会产生不同等待，固定减负也会过量

假设每行代价为 c，主线程独占通信代价为 M，两线程各有 q 行。移交 d 行后，单步完工时间粗估为 `max(M + (q−d)c, (q+d)c)`，平衡点为 `d ≈ M/(2c)`。[上轮独立测量](../evidence/hybrid-wait/summary.csv)正序 1024²、4×2 的纯交换约 28.42 µs，128 行计算约 203.81 µs，粗估约 9 行。固定试验用 1/16 即 8 行，将 128/128 调成 120/136。这里使用纯交换时间避免把等待邻居的时间也当成恒定成本。权重没有按每组结果拟合。

线程数为 T 时以 `ceil(n/T)` 为主线程初始份额，余量用整除和余数分给 T−1 个工作线程。只有一个线程时它处理全部行。n 为 1 时只更新一次，n ≥ 2 时主线程至少保留两行。所有线程都参加步末屏障。工作线程最多只读到本地旧场首末行，只有主线程在两次 `MPI_Sendrecv` 完成后读取接收的幽灵行。每个内点的五点模板、时间层、稳定性条件和浮点运算顺序均不变。

| 诊断配置，192 步 | overlap 步末等待差 A / B（µs） | weighted 步末等待差 A / B（µs） | overlap / weighted 配对比 A / B |
|---|---:|---:|---:|
| 1024²，4×2 | +98.38 / +51.19 | +93.19 / +25.66 | 1.073 / 0.922 |
| 1024×256，1×2 | +7.05 / +8.67 | −31.74 / −15.07 | 0.959 / 0.949 |

4×2 的 B 批，主线程每步计算从 187.18 降到 174.86 µs，工作线程从 194.44 升至 204.40 µs。等待差缩小，正式计时却变慢。等待差反映组内谁先到达，整体求解仍受最慢进程、邻居到达时间与主线程交换影响。独立的诊断轮也无法解释某个正式轮次的瞬时延迟。

1×2 保持每进程行数和列数，邻居为 `MPI_PROC_NULL`，主线程调用 MPI 仅约 0.16～0.19 µs/步。照搬 8 行减负后，等待差变负，主线程开始等工作线程，候选两批分别只赢了 2/8 和 0/8。这是过量移交会造成反向失衡的直接例子。该对照还改变了总核数、全局场形和共享缓存竞争，不能用两行的耗时差估算通信成本。

### 3. 扫行顺序的收益随工作集变化

在双缓冲中，本步最后写入的行会成为下步输入。交替扫行尝试先复用这部分行，同时让内层列循环保持连续。按每个线程平均拥有的行估算，两层占用约为 `2 × 8 × (nx+2) × ny / (进程数 × 线程数)` 字节，未计邻行与其他对象。WSL 报告每核 L2 为 1 MiB，L3 为 32 MiB。下表只比较 4×2 的 `overlap → alternating`，未命中为每千次内点更新的通用事件数。

| 内点与步数 | 双层/线程 | A 未命中 | B 未命中 | 配对比 A / B | 候选共胜出 |
|---|---:|---:|---:|---:|---:|
| 256² × 1536 | 0.126 MiB | 24.37 → 21.86 | 24.09 → 20.78 | 1.001 / 0.956 | 7/16 |
| 1024² × 192 | 2.004 MiB | 18.74 → 18.84 | 18.59 → 17.96 | 1.010 / 0.988 | 8/16 |
| 2048² × 48 | 8.008 MiB | 22.57 → 25.56 | 20.35 → 24.94 | 1.019 / 1.009 | 9/16 |
| 3072² × 24 | 18.012 MiB | 20.15 → 22.87 | 18.99 → 22.18 | 0.929 / 0.950 | 4/16 |

- 在 3072²，平均每个线程两层数据约为所报 L2 的 18 倍，可能保留下来的尾段占比有限。交替扫行的耗时中位数从 112.34 增至 115.29 ms、从 130.91 增至 133.07 ms。两批主线程与工作线程计算时间均增加，分项与未命中上升方向一致。未测硬件预取命中、实际内存流量或各缓存层，无法进一步确定主因。
- 在 256²，未命中下降也未换来稳定收益。每步只有 32 行/线程，单独计时的通信与循环控制等开销值得关注。1024² 的引用事件从 1114 降到 901、从 1106 降到 859 次/千点，未命中变化却很小。仅凭引用数下降无法预测提速。
- 同一 1024² 改为 2×4，交替扫行的配对比为 1.098、1.013，两批各赢 5/8。2048²、4×2 上仅减负从 A 的 75.72 → 86.44 ms 翻转到 B 的 100.59 → 87.23 ms。工作集大小、分区界面与线程组大小要一起记录。

对照阅读 [ParRes/Kernels 的二维 OpenMP 星形模板](https://github.com/ParRes/Kernels/blob/45bb3ee6587ccd619db9ece897e933bc8254e1dc/Cxx11/stencil_openmp.hpp#L1-L16)和[预热循环](https://github.com/ParRes/Kernels/blob/45bb3ee6587ccd619db9ece897e933bc8254e1dc/Cxx11/stencil-openmp.cc#L182-L222)。可借鉴尾块裁剪、块内连续列访问与预热隔离。该基准会累加输出并刷新输入，不能把其时间代入 Heat2D。此处保留整行分工，未复制或运行上游代码。

## 测量与正确性

- [环境与编译命令](../evidence/hybrid-balance/environment.txt)和[长测环境](../evidence/hybrid-balance/confirm.txt)记录了 Ryzen 9 8945HX、WSL2、Windows Balanced、GCC 13.3、Open MPI 4.1.6、Release、`-O3 -ffp-contract=off`。正式采集关闭可选 SIMD 实验套件，编译器仍可自动向量化。用 [launch](../scripts/hybrid.py) 为各进程分配互不重叠的 CPU，核对 OpenMP 回报的实际线程位置。八核布局使用 0、2、4、6、8、10、12、14，单进程对照只使用前两个。
- [测量程序](../tools/hybrid_balance.cpp)每种策略预热 1 次。每次复原同一初场并在 MPI 屏障后用 `MPI_Wtime` 计整段推进，以 `MPI_MAX` 取本次最慢进程。初值、收集、误差检查和输出在计时外。每个批次每组 8 轮中，每个策略在每个位置出现一次，轮内相邻的有序策略对各出现一次。B 批反转配置次序，也变更策略顺序。不删异常值。
- 另跑 5 轮诊断，顺序没有覆盖完整的 8 个位置。每个线程用 `omp_get_wtime` 记录通信、通信后等待、行计算和步末等待。每次先对同类线程跨进程取平均，再除以步数，最后跨轮取中位数。等待差先逐轮算工作线程均值减主线程均值，再取中位数。分项有重叠，不能加总为最慢进程耗时。MPI 调用包含等待邻居到达的时间。
- [TeamCounters](../tools/team_counters.hpp) 为每个线程打开一组 Linux `perf_event_open` 用户态计数器，校验线程身份与运行时间，拒绝复用计数。线程计数求和后除以全场更新量，周期反映总 CPU 工作量。计数范围包含用户态 MPI、OpenMP 自旋、读钟和计数器依次启停开销。WSL2 的通用 `cache-references`、`cache-misses` 不指明缓存层级，不能换算为 DRAM 字节。
- [初始场与步长](../include/heat2d/experiment.hpp)使用非对称正弦场，`rx + ry = 0.25`。包括预热在内，每次求解都收集当前和上一时间层，将全部物理网格点与串行结果比较，拒绝非有限值或最大差超过 `1e-12` 的样本。存档的 [768 次正式求解](../evidence/hybrid-balance/timings.csv)、[128 次追加求解](../evidence/hybrid-balance/confirm.csv)与 [480 次诊断](../evidence/hybrid-balance/threads.csv)最大差均为 0。CSV 分别按进程或线程存多行，不能把行数当作重复次数。
- [独立双层测试](../tests/hybrid_fields.cpp)覆盖非整除分区、单行、空闲线程、跨进程扰动、0/1/2/7 步与 7+11 步续算，另查指针奇偶和诊断行数。11 种布局各 1200 组，[最大差均为 0](../evidence/hybrid-balance/fields.log)。独立 Python 全场对照最大差 5.55×10⁻¹⁶。两种主要布局各 8 种策略的[收敛表](../evidence/hybrid-balance/convergence.log)与[串行表](../evidence/convergence.csv)逐字节一致。固定终止时刻 1/64，N=128 对解析解的最大误差 5.68705×10⁻⁶，联合细化末阶 2.00016。与串行零差仍包含离散误差。

## 从项目根目录复现

在 Ubuntu 24.04 用普通用户执行。需要 CMake、Ninja、G++、Open MPI、OpenMP、Python 3.10+。画图另需 Matplotlib。只做[离线复核](../tests/balance_records.py)可直接运行下一段，无需 MPI 或计数权限。

```bash
set -e
cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build build-hybrid -j 8
ctest --test-dir build-hybrid --no-tests=error --output-on-failure
export OMP_DYNAMIC=false OMP_WAIT_POLICY=PASSIVE
for t in 1 2 4 8; do
  for p in 1 2 3 4; do
    if ((p*t<=8)); then mpirun --bind-to none -n "$p" build-hybrid/hybrid_fields "$t"; fi
  done
done
for p in 4 2; do
  for mode in baseline local linear split overlap alternating weighted combined; do
    mpirun --bind-to none -n "$p" build-hybrid/heat2d_hybrid --threads "$((8/p))" \
      --schedule "$mode" verify > "build-hybrid/$p-$mode.csv"
    cmp "build-hybrid/$p-$mode.csv" evidence/convergence.csv
  done
done
```

跨编译器复现实验时，若十进制末位不同，先核对全场误差和阶次。另见 [Debug 与 ASan/UBSan](hybrid.md#debug-检查) 和[测试记录](../evidence/hybrid-balance/validation.log)。

```bash
set -e
data=evidence/hybrid-balance
out=build-hybrid/replay
python3 -B scripts/balance_report.py "$data" "$out" --confirm
for f in summary.csv effects.csv confirm_summary.csv; do cmp "$data/$f" "$out/$f"; done
python3 -B tests/balance_records.py -v
python3 -B scripts/balance_plot.py "$data" "$out/balance.png"
```

[重新采集](../scripts/balance_run.py)需要至少 8 个可绑的不同核心、Linux taskset、libgomp 和 Open MPI。先确认电源模式，按实际值修改标签，使用新目录。若系统不提供计数权限，省略第一条采集命令的 `--counters` 即可单独分析计时和等待，汇总的计数列留空。追加长算例只做计时。若跳过追加测量，复算时也省略 `--confirm`。

```bash
set -e
run=build-hybrid/new-balance
python3 -B scripts/balance_run.py build-hybrid "$run" --power 'Windows Balanced' --counters
python3 -B scripts/balance_run.py build-hybrid "$run" --power 'Windows Balanced' --confirm
python3 -B scripts/balance_report.py "$run" "$run" --confirm
python3 -B scripts/balance_plot.py "$run" "$run/balance.png"
```

**留给读者的实验**　若把主线程让出的份额从 1/16 改为 1/32，先预测单进程与四进程时等待差的变化。同步调整分行校验，在新目录复测，保留双层误差和每轮耗时。怎样判断变化来自工作分配还是运行环境？
