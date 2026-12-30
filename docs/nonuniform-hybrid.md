# 非均匀网格的混合并行与单线程屏障实验

**H101～H102 · 2026-12-28**　[混合推进](../src/nonuniform_hybrid.cpp)在 `c4862ed` 接入，[四核实测、可选优化和回放](../evidence/nonuniform-hybrid/)见 `6dd8205`。本机单进程能放下全部网格时，优先用独立 OpenMP。三种规模下，它的推进中位数和 P90 都最低。需要按进程分区时，2×2 可以作为起点。当前数据不足以断定大网格上 2×2 稳定优于独立 MPI。

## 同一组四个核心怎样分配

固定 96 步。每格为 **中位数 / P90，单位 ms**。进程数 × 每进程线程数包含主线程，串行只用第一个核心。1×4 和 4×1 用于衡量混合入口退化到单进程或单线程时的额外成本。2×2 同时使用进程间通信和进程内并行。

| 入口 | 65² 节点 | 257² 节点 | 1025² 节点 |
|---|---:|---:|---:|
| 串行 | 1.049 / 1.238 | 13.883 / 16.850 | 252.536 / 279.054 |
| OpenMP 4 线程 | **0.407 / 0.548** | **3.845 / 4.523** | **63.681 / 76.108** |
| MPI 4 进程 | 0.632 / 0.877 | 4.747 / 6.772 | 70.367 / 85.921 |
| 混合 1×4 | 0.563 / 0.896 | 4.230 / 5.934 | 67.406 / 80.452 |
| 混合 2×2 | 0.806 / 1.143 | 4.885 / 6.110 | 70.015 / 86.796 |
| 混合 4×1 | 0.984 / 1.441 | 5.180 / 6.473 | 73.576 / 102.654 |

![各规模的推进中位数、P90 与串行加速比](../evidence/nonuniform-hybrid/performance.png)

- OpenMP 的配对加速比分别为 **2.56、3.56、3.97 倍**。尽管 1×4 无需交换相邻行，它仍沿用分区、参数核对和每步两次同步。相对独立 OpenMP，中位耗时分别高 38.47%、10.04%、5.85%。最后一项的重抽区间跨零。
- 2×2 在 65² 上比独立 MPI 多用 27.45% 的中位时间。到 1025²，两者中位数只相差 0.352 ms。以独立 MPI 为基准，2×2 节省 0.50%，95% 配对重抽区间为 −6.80%～8.63%，P90 节省 −1.02%，区间为 −23.10%～15.69%。
- 4×1 在 65² 上比独立 MPI 多用 55.64% 的中位时间。它只创建单线程团队，仍然调用 OpenMP 屏障。为分离这项成本，后面另做一次三方案配对实验。

[原始样本](../evidence/nonuniform-hybrid/samples.csv) · [分批汇总](../evidence/nonuniform-hybrid/summary.csv) · [全部方案的配对区间](../evidence/nonuniform-hybrid/effects.csv)

## 通信和同步分别占多少

![最慢进程分段与线程平均等待](../evidence/nonuniform-hybrid/phases.png)

下表仅取 2×2。各列为 12 次独立诊断的均值，单位 ms。同一行的主线程数据全部来自该轮推进耗时最长的进程。

| 节点 | 推进 | 主线程计算 | 主线程屏障 | 相邻行交换 | 异常归约 | 团队人均等待 | 人均等待占推进 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 65² | 0.952 | 0.306 | 0.282 | 0.183 | 0.129 | 0.452 | 47.5% |
| 257² | 5.347 | 4.099 | 0.388 | 0.270 | 0.488 | 1.232 | 23.0% |
| 1025² | 71.679 | 61.247 | 0.934 | 3.220 | 5.895 | 9.569 | 13.3% |

在 65² 上，两项 MPI 调用合计约 0.312 ms，已接近主线程的计算时间。在 1025² 上，通信与归约合计增至约 9.115 ms，占推进时间的比例从约 33% 降到 13%。方形网格每步的行交换量随边长增长，更新节点数随边长平方增长。异常标志只有一个整数，归约仍可能耗时数毫秒，因为每个进程都要等其他进程到达。跨区的真实传输成本、负载不均和调度暂停无法单凭这些时间拆开。

**分段读法**　独立 OpenMP 的计算与等待取所有线程平均。混合版的 `compute` 和 `barrier` 仅计主线程，`team_compute` 和 `team_wait` 另取全队人均值。其他线程在主线程归约和换层时可能已经到达屏障，团队等待与 MPI 时间有重叠。初次发布场数据的屏障、最后离开并行区等未单列时间落入其余项。散发、汇集分别取各进程耗时最大值，单列在推进之外。以 1025² 的 2×2 为例，散发和汇集均值分别为 7.359 和 2.746 ms。端到端估算还需考虑这两项。

[诊断表](../evidence/nonuniform-hybrid/phases.csv)中 `profile_ratio` 是诊断中位数除以正式中位数。独立 OpenMP 在 65² 上约为 1.14。诊断与正式推进分开执行，采样和运行波动都能改变比值。性能排名只使用未插入分段探针的计时。

## 单线程进程能否省去屏障

每个进程只有一个线程时，两道步内屏障都没有同伴需要等待。开启 `HEAT2D_NONUNIFORM_SKIP_SOLO_BARRIERS` 会省去每进程 96 × 2 次屏障调用，保留初始同步、每步两次 `MPI_Sendrecv` 和一次异常归约。多个线程仍执行原有的两次屏障。

独立实验每个区组都重新运行原版、跳过屏障版和独立 MPI，三者的六种先后顺序在每批各出现一次。以下每格为前后版本的毫秒数。降幅为正代表耗时降低，括号内为分批配对重抽的 95% 区间。用同组的原版作为基准。

| 节点 | 中位数前 → 后 | 降幅 | P90 前 → 后 | 降幅 | 同组独立 MPI 中位数 / P90 |
|---|---:|---:|---:|---:|---:|
| 65² | 0.942 → 0.732 | 22.30%（10.88～30.77） | 1.240 → 1.208 | 2.58%（−24.85～31.82） | 0.598 / 0.851 |
| 257² | 5.054 → 4.701 | 6.98%（−4.77～10.65） | 5.827 → 9.442 | −62.03%（−88.26～7.67） | 4.609 / 5.283 |
| 1025² | 68.590 → 70.206 | −2.36%（−5.25～2.85） | 72.650 → 93.507 | −28.71%（−84.69～0.88） | 66.314 / 70.964 |

**保留为实验选项，默认关闭。** 65² 原版的屏障诊断均值为 0.201 ms，与正式中位数节省的 0.210 ms 接近。但两批的中位降幅分别为 28.49% 和 0.95%。257² 的 P90 在第一批降低 14.66%，第二批反而提高 90.00%。三个规模合并各自两批后，P90 降幅区间都包含零。样本支持小网格有中位收益，尚无稳定降低尾延迟的证据。

第二批 1025² 的第 4 区组有一条跳过屏障版诊断记录。推进 140.67 ms，其中计算段 130.44 ms，相邻行交换 6.88 ms，归约 2.77 ms。同批六条诊断的平均计算段由 57.65 增至 69.86 ms，平均归约由 6.59 降至 4.77 ms。变慢可出现在计算段。诊断与正式轮次独立，不能据此给某一条正式慢轮归因。下一步可按进程同时采集低频线程 CPU 时间、墙钟时间和上下文切换，区分计算负担和未获调度的时间。

[配对程序](../scripts/nonuniform_single.py) · [全部轮次和启动负载](../evidence/nonuniform-hybrid/single/runs.csv) · [两批与合并结果](../evidence/nonuniform-hybrid/single/comparison.csv)

## 线程、进程和物理边界如何协作

[公开接口](../include/heat2d/nonuniform_hybrid.hpp)要求所有进程由 MPI 初始化线程在 OpenMP 区域外共同调用，线程支持至少为 `MPI_THREAD_FUNNELED`。调用者要保证线程身份。CLI 用 `MPI_Init_thread` 初始化并关闭动态缩减线程数。进程间先比对步数、线程数、物性、四边条件、坐标轴长度及每一个节点的坐标。线程团队实际大小也要一致。任何一方的参数不匹配都要先共同退出，避免部分进程已进入下一次通信。

1. [MixedSlab](../src/mixed_mpi.cpp) 按物理行分区，两端各留一行 halo。沿用独立 MPI 入口的参数校验和两层分发、汇集。每个进程持有全局坐标轴及局部温度。非均匀网格沿 y 的权重必须使用全局行号 `first+j`，本地第 `j` 个物理行的内存偏移为 `(j+1)*cols`。
2. [NonuniformStep](../src/nonuniform.cpp) 从全局距离和控制体宽度构造系数。固定温度在首次交换前投影，零步也投影。每步只交换旧层整行，包括两端侧壁。实物边界由全局坐标识别，分区交界仍按内部通量处理。
3. [混合推进](../src/nonuniform_hybrid.cpp) 一次调用只建立一个线程团队。初始化线程首次交换后同步发布数据。各线程静态分行，读旧层、写新层。第一道步内屏障保证所有写入结束。主线程归约成功标志、交换两层指针，并在还有下一步时更新 halo。第二道屏障发布新指针和相邻行。没有分到行的线程也必须参与同步。
4. 若某个节点溢出，工作线程只设置原子标志。多进程用 `MPI_MIN` 汇总成功标志，一处失败时所有进程保留最后成功的当前层，离开并行区后统一抛出异常。失败步已写过的另一个缓冲区不能当作有效上一层。参数拒绝则要求两层均保持不变。混合版始终逐步检查，`HEAT2D_NONUNIFORM_BATCH` 仅影响独立 MPI。
5. 单进程跳过步内行交换和错误归约，启动时仍核对参数。多进程 96 步每个进程实际调用 `Sendrecv` 192 次，步内 `Allreduce` 96 次。物理端的 `MPI_PROC_NULL` 也计作调用。用 [PMPI 包装器](../tests/nonuniform_scale.cpp) 在计时之外检查调用线程及次数。

可对读 CSC 的 [二维热传导混合并行示例](https://github.com/csc-training/hybrid-openmp-mpi/blob/595ee62e3583f64420f85e9f2bcd316def94406d/heat-hybrid/cpp/solution/main.cpp#L21-L85)。它申请 `MPI_THREAD_SERIALIZED`，可以由 `single` 选择一个线程交换。Heat2D 的 `FUNNELED` 限定调用线程，因此在团队内使用 `master` 并显式同步。仅核读示例，未引入其代码或依赖。

## 数值证据

- **独立解析解**　`verify` 采用 $T=20+40e^{-(a^2+b^2)t}\sin(ax)\cos(by)$，$a=3\pi/4,\ b=\pi/4$，$\alpha=1,\ k=2$。四组混合配置在 16、32、64、128 个区间上与串行输出逐字节一致。最细一级最大误差为 $7.897\times10^{-4}$，控制体加权 $L_2$ 误差为 $1.663\times10^{-4}$，对应阶数 1.99882 和 2.00660。[收敛表](../evidence/nonuniform-hybrid/convergence.csv)
- **两层与异常**　1×4、2×2、4×1、4×2 各做 1,810 次[双层对照](../evidence/nonuniform-hybrid/consistency.csv)，共 7,240 次，最大温差均为 0。4×2 专用于回归。81 种边界排列覆盖两个行数和连续推进 0、1、2、7、16 步，包含单行分区、线程空分配和不能整除的行数。另核查分段调用、坐标或线程数不一致、越界步长及成功 0、1、97 步后的单侧溢出。
- **独立热量收支**　[HeatAudit](../tests/nonuniform_heat.hpp) 从节点中点重建控制体，以旧层温差逐条计算通量。单元储热变化为 $(k/\alpha)w_i^x w_j^y(T^{n+1}_{ij}-T^n_{ij})$。出流取正。某分区的储热变化加上该步外边界及跨区流出的热量应为零。切口通量在两个相邻分区异号入账，全域相消。固定温度节点由维持温度所需的热量闭合。详见[收支推导](nonuniform-parallel.md)。
- **验收上限**　双层最大绝对温差 ≤10⁻¹²，节点、分区、全域逐步残差均 <10⁻¹²，全域累计残差 <10⁻¹¹。多分区要求绝对跨区热量非零。4 组 × 5 个算例 × 200 步的[非等距小网格核算](../evidence/nonuniform-hybrid/balance.csv)累计残差最大 2.28×10⁻¹⁴。[测速规模核算](../evidence/nonuniform-hybrid/heat.csv)逐步检查 3 组 × 3 个网格 × 96 步，并与一次连续 96 步对照。其分区、全域逐步、全域累计残差最大分别为 8.47×10⁻¹⁷、1.88×10⁻¹⁵、1.81×10⁻¹⁵。
- **每次测速都验算**　主实验 648 次正式和 216 次诊断，屏障实验 324 次正式和 108 次诊断。共 1,296 次 96 步推进，逐点比较最终两层与同网格串行基准，两层最大绝对温差均为 0。逐步热量审计在计时外单独运行。

## 如何复现

环境见[记录](../evidence/nonuniform-hybrid/environment.txt)。WSL2 Ubuntu 24.04，Ryzen 9 8945HX，GCC 13.3，Open MPI 4.1.6。项目根目录执行以下命令，使用 C++17、CMake、Ninja 和 Python 3.10+。绘图还需要 Matplotlib 及中文字体。Linux 上的绑定命令采用 Open MPI 语法。

```bash
set -euo pipefail
root=$(mktemp -d "$PWD/build-nuh.XXXXXX")
for opt in OFF ON; do
  b="$root/$opt"
  cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off' \
    -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
    -DHEAT2D_NONUNIFORM_PACKED=ON -DHEAT2D_NONUNIFORM_BATCH=OFF \
    -DHEAT2D_NONUNIFORM_SKIP_SOLO_BARRIERS="$opt"
  cmake --build "$b" -j 6 --target heat2d_nonuniform heat2d_nonuniform_hybrid \
    nonuniform_hybrid_scale nonuniform_hybrid_tests nonuniform_team_bench
  ctest --test-dir "$b" -R '^nonuniform_hybrid_' --no-tests=error --output-on-failure
  python3 -B scripts/nonuniform_hybrid_check.py "$b" "$root/check-$opt"
done
for csv in consistency balance heat convergence; do
  cmp "$root/check-OFF/$csv.csv" "$root/check-ON/$csv.csv"
done
OMP_NUM_THREADS=2 mpiexec --bind-to none -n 2 "$root/OFF/heat2d_nonuniform_hybrid" verify
```

[测试脚本](../scripts/nonuniform_hybrid_check.py)还用 `limit`、`uniform` 和 `verify` 检查命令行的一致性。一个检查定温投影和边界推进的小例子可用 `OMP_NUM_THREADS=2 mpiexec --bind-to none -n 2 "$root/OFF/heat2d_nonuniform_hybrid" uniform 13 10 0.67 -0.38 17 0.0001 20 D:40 R:2:0 N:4 R:2:10`。`uniform` 指均匀初温。

在负载稳定时继续执行。若 CPU 拓扑不同，两条命令同时改成四个不同核心的可用逻辑 CPU。运行目录必须尚不存在。

```bash
out="$root/results"
python3 -B scripts/nonuniform_hybrid_run.py "$root/OFF" "$out" --cpus 0 2 4 6
python3 -B scripts/nonuniform_single.py "$out/single" --builds "$root/OFF" "$root/ON" --cpus 0 2 4 6
~/.venvs/science/bin/python -B scripts/nonuniform_hybrid_plot.py "$out"
```

仅复算已存的表格无需启动求解器。以下命令在临时目录重建表格并核对存档，保持原始记录不变。

```bash
python3 -B tests/nonuniform_hybrid_records.py -v
```

完整回归另用 `cmake --build "$root/OFF" -j 6` 和 `ctest --test-dir "$root/OFF" -j 18 --no-tests=error --output-on-failure`。实测构建和检查见[验证日志](../evidence/nonuniform-hybrid/validation.log)。

## 比较口径与限制

- [算例](../tools/nonuniform_bench.cpp)采用单位正方形，$\alpha=k=1$，左右下上四边为 `D:20 R:2:0 N:4 R:2:10`，$T_0=20+40\sin(\pi x)\sin(\pi y)$。按轴偏置 0.6、−0.4 拉伸。`n` 表示区间数，每轴有 `n+1` 个节点。每个网格用自身稳定上限的 80% 作为步长。统一的是更新次数，各网格的物理终止时间不同。收敛检验另用相同终止时间。
- [启动器](../scripts/nonuniform_hybrid_run.py)固定来宾系统报告的 CPU 0、2、4、6。串行用 0，独立 OpenMP 显式指定线程位置，MPI 关闭启动器自动绑定。按进程号、线程号依次分配 CPU，每种规模开始前核验亲和性。混合版依赖 libgomp 复用预备团队，没有逐步追踪迁移。每次启动前采样 0.4 秒，四核平均占用 ≤5%、峰值 ≤25% 才运行。最多尝试 30 次，超限退出。主实验的[负载记录](../evidence/nonuniform-hybrid/load.csv)显示最多尝试 3 次。所有计时样本保留。
- 每批 6 个区组，主实验使用 Williams 设计平衡启动位置和相邻顺序，同组内各入口以相同顺序跑网格，区组间交替正序与倒序。每个规模先预热 8 步，重置初值后做 3 次无分段探针的 96 步推进，再单独做 1 次诊断。多进程逐轮取各进程本地推进时间的最大值。计入参数核对、权重构造和投影，不含启动、分发、汇集、写盘和正确性核验。
- [统计脚本](../scripts/nonuniform_hybrid_report.py)对每个方案和规模合并两批共 36 次正式计时。P90 在排序下标 $0.90(m-1)$ 处线性插值。加速比取同批、同区组、同轮次的串行耗时与并行耗时之比的中位数。降幅按 $100(1-t_{\rm after}/t_{\rm before})$ 计算，分别代入两组的中位数或 P90。每批内对完整区组有放回重抽 3,000 次，保留组内配对和重复次数，取 2.5% 与 97.5% 分位点。两批共 12 个启动区组，长尾区间仍较宽。结果限于本机、这组核心和这个算例，尚未验证跨节点、原生 Linux 或宿主调度。
