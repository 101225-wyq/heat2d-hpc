# H19～H20 · MPI 通信与计算重叠能节省多少时间？

[计算顺序](#计算顺序) · [实测结果](#实测结果) · [复现方法](#复现方法) · [主测原始记录](../evidence/overlap/ranks.csv) · [加长复测](../evidence/overlap/confirm/ranks.csv)

## 计算顺序

每个 rank 只更新自己拥有的行。设局部行号为 1 到 m，上下幽灵行是 0 和 m+1。五点差分算第 j 行只读旧场的 j−1、j、j+1 行，写入下一时间层。通信期间可以更新第 2 至 m−1 行，首末行要等邻居的数据到达。下图用 12 行和 3 个进程说明一个时间步的数据依赖。

![三个进程的收发方向与可提前更新的行](../evidence/overlap/partition.svg)

| `--exchange` 参数 | 一个时间步的顺序 | 对照目的 |
|---|---|---|
| `blocking`，默认 | 两次 Sendrecv → 整块更新并交换双缓冲 | 沿用已验证的基线 |
| `immediate` | 先发起两收两发 → Waitall → 整块更新并交换 | 测改变消息调度的影响 |
| `split` | 先发起两收两发 → Waitall → 内部行 → 首末行 → 交换 | 测拆分循环与遍历顺序的代价 |
| `overlap` | 先发起两收两发 → 内部行 → Waitall → 首末行 → 交换 | 与 split 比较，隔离移动等待位置的影响 |

[post_halos](../src/mpi_halo.hpp) 先投递两个 Irecv，再用 Isend 向上送首行（tag 0），向下送末行（tag 1）。每条消息包含左右边界，共 n+2 个 double。MPI_PROC_NULL 方向保持零边界。请求完成前只读旧场的自有行，不改写发送缓冲、不访问接收缓冲。[update_range](../src/sweep.hpp) 用左闭右开区间，单独计算时不交换缓冲。m=1 时两个发送共用一行，各自有独立的接收位置，只算一次首行。m=2 时两行全是边缘。m≤2 时没有可提前计算的行。

[命令行分派](../src/mpi.cpp) 支持默认核和 `--simd`，进入时间循环前决定通信顺序。[向量化内核](../src/simd/control.cpp) 复用相同的逐点公式，整块和分行两条路径均在[最终二进制](../evidence/overlap/instructions.txt)中确认了 YMM 寄存器上的 vmulpd。性能实验全程使用 auto256，禁用 fast-math 和 FMA 收缩。

## 正确性

- [双时间层回归](../tests/mpi_fields.cpp) 对首个分区末行加扰动，分别回收计算后的两个时间层，检查指针奇偶、左右边界和所有自有行。9 种宽度 × 4 种高度 × 5 种步数 × 4 种通信 × 2 种计算核 × 2 种计时模式 × 6 档进程数共 17280 组，包含 1 行、2 行、余数分配和 SIMD 尾部。与禁用向量化的标量核最大绝对差为 0。
- [解析解](../evidence/convergence.csv) 在 t=1/64、Δt=h²/8 下细化，最细网格 N=128 的最大误差为 5.68705×10⁻⁶，末阶 2.000157。1、2、3、4、8、16 进程共 48 份收敛表与标量结果匹配。N=16 只有 15 个内部行，16 进程从 N=32 开始。这里是联合细化下的二阶表现，显式 Euler 的时间精度仍是一阶。
- [独立 Python 公式](../tests/cli.py) 逐点核对脉冲和正弦算例，四条 SIMD 路径最大差 5.56×10⁻¹⁶ 以内，均拒绝不稳定步长。见[验证日志](../evidence/overlap/fields.log)。

## 计时方法

2026-12-26，Ryzen 9 8945HX，WSL2 Ubuntu 24.04，G++ 13.3、Open MPI 4.1.6、Windows 平衡电源模式。[环境和编译命令](../evidence/overlap/environment.txt)保留提交号、二进制 SHA256、负载与内核版本。单机每进程一个线程，在 16 个可见核心上每核只取一个逻辑 CPU，按 0、16、8、24 等顺序固定。1 进程只与 MPI_PROC_NULL 通信，可用来观察额外调度开销。

1. [采集程序](../tools/mpi_overlap.cpp)使用相同的非零初场，每轮重置双缓冲。每种方案、每种计时方式独立预热一次，再轮换顺序各测 5 次。只在推进前同步，计时包含全部时间步及必要通信，排除分发、回收、归约、CSV 输出和逐点核对。每次求解包括预热均检查全场，容差 10⁻¹²。
2. 正式测量只在推进前后读钟，每次取所有 rank 的 MPI_MAX，再对五次取中位数并保留范围。相对倍数 = 同规模、同进程数下 blocking 的中位数 / 当前方案中位数。比较 split 和 overlap 时直接用两者中位数之比。跨进程数的串行基准见[统一强扩展](unified.md)。
3. 分段计时另跑 5 次，按总耗时选中间一次，再取该次最慢 rank 的整行记录。post_s 含四个调用发起的时间，wait_s 对应 Waitall，blocking 的 wait_s 则含两次 Sendrecv 的全部时间。compute_s 包含本地更新和交换双缓冲。三段之和与 profile_s 之间留有读钟和循环开销。耗时反映进入 MPI 调用后经过的时间，受邻居到达时刻、调度和通信进展影响。
4. 1024²、2048²、3072² 内部点的主测分别推进 192、48、24 步，进程数 1、2、4、8、16。复测只选 8 和 16 进程，反转这两档的先后顺序并把步数加倍。共 420 次正式和 420 次分段求解。两批总秒数分别比较，按步时间可辅助观察变化。

## 实测结果

**维持 blocking 为默认，保留 overlap 作为可选路径。** 在这台机器上，1024²、16 进程的两批对照都支持提前计算内部行。2048² 和 3072² 的表现随批次和对照选择而变。下表数字为每个求解的中位毫秒数。最后两列大于 1 表示 overlap 更快。相同网格、相同进程数下观察等待位置，应优先看最后一列。

| 批次 | 内部网格 | 进程 | blocking | immediate | split | overlap | blocking / overlap | split / overlap |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 主测 | 1024² | 8 | 35.41 | 31.58 | 30.56 | 30.49 | 1.162 | 1.002 |
| 主测 | 1024² | 16 | 29.49 | 25.68 | 27.60 | 26.06 | 1.132 | 1.059 |
| 主测 | 2048² | 8 | 79.77 | 74.58 | 74.61 | 80.87 | 0.986 | 0.923 |
| 主测 | 2048² | 16 | 60.01 | 62.17 | 60.04 | 63.56 | 0.944 | 0.945 |
| 主测 | 3072² | 8 | 119.34 | 105.48 | 107.62 | 108.76 | 1.097 | 0.989 |
| 主测 | 3072² | 16 | 98.14 | 94.23 | 96.29 | 97.77 | 1.004 | 0.985 |
| 加长 | 1024² | 8 | 85.48 | 81.53 | 79.39 | 83.45 | 1.024 | 0.951 |
| 加长 | 1024² | 16 | 60.63 | 52.39 | 52.56 | 48.41 | 1.252 | 1.086 |
| 加长 | 2048² | 8 | 156.59 | 158.07 | 157.61 | 149.09 | 1.050 | 1.057 |
| 加长 | 2048² | 16 | 126.22 | 123.19 | 108.69 | 98.70 | 1.279 | 1.101 |
| 加长 | 3072² | 8 | 249.04 | 232.95 | 243.84 | 244.03 | 1.021 | 0.999 |
| 加长 | 3072² | 16 | 225.69 | 208.64 | 221.44 | 228.59 | 0.987 | 0.969 |

[主测全表及范围](../evidence/overlap/summary.csv) · [加长全表及范围](../evidence/overlap/confirm/summary.csv)。图中为主测，下面三幅图各自标注纵轴范围。

![四种调度的同进程相对速度与每步 MPI 调用时间](../evidence/overlap/overlap.png)

**为什么要保留 split？** 1024²、16 进程加长测，blocking 为 60.63 ms（58.75～64.14），仅换成非阻塞加立即等待就降到 52.39 ms。split 为 52.56 ms（49.97～56.90），将 Waitall 移到内部更新之后为 48.41 ms（45.94～51.31）。相对 blocking 的 1.252× 包含消息调度和循环拆分的影响。只移动等待位置对应 1.086×，即总时间再缩短约 7.9%。主测和加长测中，按相同重复编号配对的 10 次对比均快于 split。

**等待减少能否预测总耗时？** 在上述 1024² 加长测的代表样本中，split 到 overlap 的每步 Waitall 从 47.7 降到 27.0 µs，而发起请求从 2.4 升到 9.1 µs，本地计算从 80.3 升到 89.7 µs。再看 3072²、8 进程加长测，Waitall 从 395.3 降到 17.5 µs，计算却从 4497.7 升至 5350.7 µs。正式测量的总耗时几乎持平（243.84 与 244.03 ms）。分段样本用于解释可能的影响，无法直接从一个 rank 的等待差额推导真实传输时间或证明后台异步进展。

### 针对 2048² 的五批定点复测

16 进程主测与加长测的 split / overlap 从 0.945 变为 1.101。为排除步数变化，另起五批独立的 mpirun，均固定 96 步、相同 CPU 顺序和同一二进制文件。每批仍独立预热、轮换顺序并测五次。下面是各批次的正式测量中位数，单位 ms。

| 批次 | blocking | immediate | split | overlap | split / overlap |
|---|---:|---:|---:|---:|---:|
| [1](../evidence/overlap/focus/1/summary.csv) | 96.83 | 88.45 | 88.00 | 90.82 | 0.969 |
| [2](../evidence/overlap/focus/2/summary.csv) | 90.69 | 86.37 | 91.42 | 91.26 | 1.002 |
| [3](../evidence/overlap/focus/3/summary.csv) | 84.59 | 87.47 | 91.75 | 90.52 | 1.014 |
| [4](../evidence/overlap/focus/4/summary.csv) | 103.89 | 93.22 | 97.28 | 89.21 | 1.090 |
| [5](../evidence/overlap/focus/5/summary.csv) | 101.45 | 85.18 | 94.53 | 87.27 | 1.083 |

五批 split / overlap 的中位数为 **1.014×**，25 次按编号配对的正式测量中 overlap 快 15 次。与整块更新的 immediate 比，overlap 仅一批中位数更快。即使固定步数，批间变动也足以使部分比较改变方向。尚未分离频率、内存竞争、进程调度与 MPI 进展机制的影响。所有判断限于 WSL2 单机共享内存通信。

定点复测新增 100 次正式和 100 次分段求解。七批共 1040 次计时求解，9800 行逐进程数据，实测最大绝对差 0。记录不含预热。

## 复现方法

WSL Ubuntu 24.04，在项目根目录用 Bash 运行。普通 MPI 求解需要 C++17、CMake 3.22 或更高版本以及 MPI。下列全套实验还需 Ninja、G++、AVX2、OpenMP、Open MPI、Linux 绑核接口、objdump、Python 3，绘图用 Matplotlib。本机绘图解释器是 ~/.venvs/science/bin/python。完整计时计划按本机 16 核、每核两个逻辑 CPU 编排，其他机器可用小算例和离线复算。

```bash
set -eo pipefail
cmake -S . -B build-overlap -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_SIMD=ON -DHEAT2D_OPENMP=ON \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror'
cmake --build build-overlap -j 6
ctest --test-dir build-overlap --no-tests=error --output-on-failure
mpirun -n 3 build-overlap/heat2d_mpi --simd --exchange overlap verify
python3 -B scripts/check_mpi.py build-overlap --overlap
# 本机的小实验。末三项是三个不同的可用逻辑 CPU 编号。
mpirun --bind-to none -n 3 build-overlap/heat2d_mpi_overlap 23 17 0 16 8
```

小实验应输出标题和 120 行数据。每个进程 40 条，max_abs_diff ≤ 10⁻¹²。[Release 57/57](../evidence/overlap/build-overlap.log)、[关闭 SIMD 26/26](../evidence/overlap/build-cache.log)、[Debug MPI 与 SIMD 35/35](../evidence/overlap/build-mpi-san.log)。后者启用 AddressSanitizer 与 UndefinedBehaviorSanitizer，关闭 OpenMP 和退出时的泄漏检测。复现检查器构建可用[前一轮命令](unified.md)末段。

离线复算不需要 MPI 或重新计时。下面生成临时副本并逐字节核对全部汇总表。更换 Matplotlib 或字体版本时 PNG 外观可能不同。

```bash
set -eo pipefail
work=$(mktemp -d)
cp -r evidence/overlap/. "$work/"
python3 -B scripts/overlap_report.py "$work"
python3 -B scripts/overlap_report.py "$work/confirm" --confirm
for k in {1..5}; do
  python3 -B scripts/overlap_report.py "$work/focus/$k" --focus
done
for f in summary.csv confirm/summary.csv focus/{1..5}/summary.csv; do
  cmp "evidence/overlap/$f" "$work/$f"
done
python3 -B scripts/overlap_diagram.py "$work"
~/.venvs/science/bin/python -B scripts/overlap_plot.py "$work"
echo "$work"
```

重新采集时关闭其他密集任务，先在 Windows 用 `powercfg /getactivescheme` 核对电源计划，按实际值修改 power。每次采集独占新的目录。大规模计时前先通过上面的数值检查。脚本把 CPU 绑定、指令、环境和每个进程的原始记录一同保存。

```bash
set -eo pipefail
power='Windows Balanced 381b4222-f694-41f0-9685-ff5bb260df2e'
out=$(mktemp -d build-overlap/runs.XXXXXX)
python3 -B scripts/overlap_run.py build-overlap "$out/main" --power "$power"
python3 -B scripts/overlap_run.py build-overlap "$out/confirm" --confirm --power "$power"
python3 -B scripts/overlap_report.py "$out/main"
python3 -B scripts/overlap_report.py "$out/confirm" --confirm
for k in {1..5}; do
  python3 -B scripts/overlap_run.py build-overlap "$out/focus/$k" --focus --power "$power"
  python3 -B scripts/overlap_report.py "$out/focus/$k" --focus
done
~/.venvs/science/bin/python -B scripts/overlap_plot.py "$out/main"
```

[数据校验](../scripts/overlap_report.py)按计划核对进程、CPU、行数、轮换位置、正式计时与分段计时分离、MPI_MAX 及数值误差。[自动测试](../tests/overlap_records.py)还会注入重复、缺失、错误行数、错误 CPU、NaN 和非法计时，检查脚本会拒绝坏数据。主测和加长复测来自 4684123，加长复测的环境记录显示 cmake/simd.cmake 有本地更改，内容为登记数据回归测试。五批定点复测使用 3e351c1。所有批次的求解可执行文件 SHA256 相同。

## 源码对读

先跟一遍本项目的 `post_halos` 和 `nonblocking`，再看 CSC MPI 教程 [main_nb.cpp](https://github.com/csc-training/mpi-introduction/blob/1c2834314d9af7a240988fd626e8e9abdcf36b26/heat-equation/cpp/solution/main_nb.cpp#L47-L57) 与 [core_nb.cpp](https://github.com/csc-training/mpi-introduction/blob/1c2834314d9af7a240988fd626e8e9abdcf36b26/heat-equation/cpp/solution/core_nb.cpp#L8-L84)，对照四个请求、计算内行与边缘行的顺序，以及分区只有一行时会执行几次更新。该示例采用 [MIT 许可](https://github.com/csc-training/mpi-introduction/blob/1c2834314d9af7a240988fd626e8e9abdcf36b26/LICENSE)，本阶段只阅读，未运行或复制上游代码。有关缓冲区读写时机见 [MPI 4.1 §4.7.2](https://www.mpi-forum.org/docs/mpi-4.1/mpi41-report/node73.htm)，有关实现对通信重叠的支持见 [§4.7](https://www.mpi-forum.org/docs/mpi-4.1/mpi41-report/node71.htm)。
