# 混合并行的通信、同步与带宽

固定 8 个核心后，能否在 MPI 交换幽灵行时先推进一部分内行？这里比较 3 种调度，物理问题、五点模板、双精度存储和两次阻塞式 `MPI_Sendrecv` 保持一致。每步都交换幽灵行。下面的计时均来自单台 WSL2 主机，进程间通信走本机环境。

后续的[缓存局部性与线程分工实验](hybrid-balance.md)在这三种调度上新增五种对照，单独检查 1024²、4×2 的退步。本页数据保留上轮口径。

## 如何实现重叠

读 [MPI 驱动](../src/mpi.cpp) → [交换两行](../src/mpi_domain.hpp) → [线程分工和时间推进](../src/mpi_hybrid.hpp)。入口为 `heat2d_hybrid --threads T [--schedule MODE]`，调用 MPI 的始终是初始化 MPI 的主线程。

| MODE | 分行和双缓冲 | 每步的线程同步 |
|---|---|---|
| baseline（默认） | 原有静态整行循环，主线程交换 Field 的两个 vector | 主线程通信后等齐，行循环结束再等齐 |
| split | 主线程负责首末行及一部分内行。所有线程独立交换指针 | 保留通信后的屏障和步末屏障 |
| overlap | 与 split 的分工、访问次序和指针交换相同 | 工作线程直接推进内行，只在步末等齐 |

`baseline / overlap` 回答整项改动快了多少。`split / overlap` 单独比较能否提前开始内行计算。两者都以耗时之比计算，大于 1 表示 overlap 更快。原版和 split 之间同时改变了指针和行的分工，不能只归因给其中一个因素。

**以每进程 8 行、4 线程为例。** 按 8、1、2、3、4、5、6、7 的顺序分配任务。线程 0 完成通信后算第 8 和 1 行，其他线程同时处理 2～3、4～5、6～7 行。内行的五点模板最多读到第 1 和第 8 行，无需读正在接收的第 0 和第 9 行。只剩 1 行时主线程只算一次，空闲线程也要参加步末屏障。

并发时只读发送行，写入另一块存储。完成当前层的全部读写后，所有线程才交换各自的指针。离开并行区后，奇数步对 Field 交换一次，偶数步保持原顺序。参见 [MPI 发送缓冲区读取规则](https://www.mpi-forum.org/docs/mpi-4.1/mpi41-report/node598.htm)、[Sendrecv](https://www.mpi-forum.org/docs/mpi-4.1/mpi41-report/node62.htm) 和 [OpenMP barrier](https://www.openmp.org/spec-html/5.2/openmpsu119.html)。等待测量参考了 [EPCC 的均衡和错峰屏障案例](https://github.com/EPCCed/epcc-openmp-microbenchmarks/blob/94628c25ef2b37b2e9bcc3ed7a6f7cd5cbac459a/openmpbench_C_v40/syncbench.c#L200-L222)，未复制或运行上游代码。

## 怎样复现

在 WSL2 项目根目录，以普通用户运行。单独开启 MPI 或 OpenMP 时不会生成混合程序。

```bash
cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build build-hybrid -j 8
ctest --test-dir build-hybrid -R '^hybrid_' --no-tests=error --output-on-failure
for mode in baseline split overlap; do
  mpirun --bind-to none -n 3 build-hybrid/heat2d_hybrid --threads 2 --schedule "$mode" verify > "build-hybrid/$mode.csv"
  cmp "build-hybrid/$mode.csv" evidence/convergence.csv
done
```

[两层对照](../tests/hybrid_fields.cpp) 覆盖窄行、首块末行扰动、非整除分区、线程多于行、零步、奇偶步和 7 步后续算 11 步。每个布局有 3 列宽 × 4 行数 × 5 种推进 × 3 种调度 × 2 种计时开关。另用 [Python 独立公式](../tests/cli.py) 逐点检查脉冲和正弦，验证非法选项、不稳定步长和线程受限时的退出。最大绝对差阈值为 10⁻¹²。跨工具链时先检查数值和观测阶，逐字节相同只作为本机的额外检查。

```bash
# 离线复算只用 Python 标准库，绘图另需 Matplotlib
python3 -B scripts/hybrid_report.py evidence/hybrid-wait > build-hybrid/replay-wait.csv
cmp build-hybrid/replay-wait.csv evidence/hybrid-wait/summary.csv
~/.venvs/science/bin/python -B scripts/hybrid_plot.py evidence/hybrid-wait build-hybrid/wait.png

# 重测需 Linux、Open MPI、GCC/libgomp、Ninja、taskset 和 8 个可用核心
# 选一个尚不存在的目录，按主机实际设置记录电源模式
python3 -B scripts/hybrid_diagnose.py build-hybrid build-hybrid/fresh --power 'Windows Balanced'
python3 -B scripts/hybrid_report.py build-hybrid/fresh > build-hybrid/fresh/summary.csv
```

## 计时与判读

[采集脚本](../scripts/hybrid_diagnose.py) 复用 [CPU 绑定与环境检查](../scripts/hybrid.py)。本机为 Ryzen 9 8945HX，WSL2 Ubuntu 24.04，G++ 13.3 Release、Open MPI 4.1.6，Windows 平衡模式。每个可见核心取一个逻辑 CPU，使用 0、2、4、6、8、10、12、14 的前缀。以 taskset 限制每进程的 CPU 集合，多线程额外核对每个线程的实际位置。[环境和编译命令](../evidence/hybrid-wait/environment.txt) 保留电源模式、负载、编译器及选项。

[诊断程序](../tools/hybrid_diagnose.cpp) 对每个配置分别做一次预热和五次正式试验。轮换三种调度，第二批反向遍历配置并反转组内轮换方向。五次不能整除三种调度，两个批次的顺序无法完全配平。每次重置初场，进程先同步，再对推进阶段计时，包含建组、同步和交换，排除启动器、初场、汇总及校验。每次先取最慢进程秒数，随后在同一批的五次间取中位数和范围。

| 记录 | 计量口径 | 解释时的限制 |
|---|---|---|
| baseline、split、overlap | 正式墙钟计时，循环内无分段读钟 | 只用这三组比较求解速度 |
| p_ 前缀的三组 | 每线程用 omp_get_wtime 读本线程的时间差。基线分段时用 nowait 加显式屏障取代循环末隐式屏障 | 分段另跑，记录时钟开销及调度扰动可能改变结果 |
| mpi_us、ready_us | 主线程两次 Sendrecv 的驻留时间；全组在通信后屏障处的平均等待 | 进程到达偏差会进入 MPI 时间，工作线程等待与通信重合 |
| compute_us、finish_us | 平均行计算时间和步末屏障等待 | 包含线程进度差、调度及屏障开销 |
| halo_us、barrier_us | 单独连续交换 512 次并核对两行数据，或一个线程组连续做 2048 次空屏障。取最慢进程摊销时间 | 两种对照不包含模板计算，不能从求解时间直接扣减 |
| useful_GBs、stream_GBs | 求解器与独立两数组加一循环均按每点读写各一个 double、共 16 B 计算。每次检查流式输出全场 | 同布局、同规模的有效带宽。缓存、写分配和额外载入会改变实际访存量 |

[复算脚本](../scripts/hybrid_report.py) 对分段耗时按进程取平均，再取五次中位数，单位为每步微秒。对每次、每进程分别检查平均线程时间预算 `exchange_s / T + ready_s + compute_s + finish_s ≤ seconds`，允许 1 微秒计时误差。不同列的中位数不能直接相加重建最慢进程耗时。原始逐进程记录保留了每次的总时间和归约结果。

[逐进程 CSV](../evidence/hybrid-wait/ranks.csv) · [分组汇总](../evidence/hybrid-wait/summary.csv) · [两层检查](../evidence/hybrid-wait/fields.log) · [测试记录](../evidence/hybrid-wait/validation.log)

## 实测结果

**保留 baseline 为默认，优先在大网格上试用 overlap。** 两种混合布局、四档规模、两批次产生 16 组同条件对照。overlap 的中位耗时有 13 组低于 baseline，15 组低于分行完全相同的 split。只比较 split 与 overlap会漏掉重排本身的代价。两批重复只反映当前机器波动，不能推断某一规模必然获益。

![固定核心数的速度比、通信驻留、步末等待和单进程带宽](../evidence/hybrid-wait/wait.png)

### 从总时间看收益

每格按 baseline → overlap 给出各自五次的中位毫秒数，括号为 (baseline − overlap) / baseline。负值表示耗时增加。比较时使用未舍入原始秒数。批次 F 和 R 的分工不变。

| 内部网格 | 步数 | 进程 × 线程 | F（ms） | R（ms） |
|---|---:|---:|---:|---:|
| 256² | 1536 | 2 × 4 | 32.61 → 29.91 (+8.3%) | 24.92 → 23.54 (+5.5%) |
| 256² | 1536 | 4 × 2 | 31.93 → 29.45 (+7.8%) | 46.97 → 43.61 (+7.2%) |
| 1024² | 192 | 2 × 4 | 52.79 → 50.57 (+4.2%) | 57.68 → 56.81 (+1.5%) |
| 1024² | 192 | 4 × 2 | 57.50 → 65.77 (-14.4%) | 50.82 → 65.48 (-28.8%) |
| 2048² | 48 | 2 × 4 | 78.24 → 79.55 (-1.7%) | 61.40 → 60.83 (+0.9%) |
| 2048² | 48 | 4 × 2 | 83.31 → 77.24 (+7.3%) | 81.68 → 78.83 (+3.5%) |
| 3072² | 24 | 2 × 4 | 117.85 → 105.97 (+10.1%) | 106.92 → 99.43 (+7.0%) |
| 3072² | 24 | 4 × 2 | 114.60 → 106.05 (+7.5%) | 105.67 → 97.50 (+7.7%) |

**为什么 1024²、4×2 反而慢了？** F 批次 baseline、split、overlap 依次为 57.50、70.23、65.77 ms，R 批次为 50.82、66.59、65.48 ms。提前开始内行在两批里都比 split 快，节省的时间不足以抵消从 baseline 换到 split 的代价。仍需单独控制任务分配、指针交换与缓存局部性，才能确定具体原因。3072²、2×4 两批中，overlap 相对 split 分别节省 13.0% 和 14.0%，相对原版分别节省 10.1% 和 7.0%。

### 分开看通信与线程等待

- **MPI 调用时间包含等待。** 3072²、4×2 的 baseline 每步两次 Sendrecv 平均驻留时间在两批中分别为 641 和 418 µs。相同宽度单做两次交换的摊销时间为 32.2 和 29.9 µs。求解时，进程到达时间差、缓存状态和系统调度都会影响 MPI 驻留时间。两者口径不同，不能用相减结果直接推算网络延迟。
- **屏障等待会转移。** 1024²、2×4，split 在通信后屏障处平均等待 36.2 和 52.1 µs，步末分别等待 24.3 和 38.2 µs。overlap 移除前一道屏障后，步末等待升到 60.3 和 85.3 µs。空屏障每次约 2.4 和 2.2 µs。结果支持线程到达时间不同的解释。主线程仍要先完成通信再算分到的行，其他线程可能先抵达步末。
- **只比较分段数字可能误判。** 首批 256²、4×2 的 baseline 计时中位数为 31.93 ms，而带读钟的版本为 53.13 ms。读钟、屏障形式和调度波动均可能改变结果。这里的归因只用于提出和筛选假设，优化结论采用无分段读钟的正式计时。

### 大网格与内存带宽

3072² 两层内点占 144 MiB，WSL 报告的 L3 为 32 MiB。单进程对照消除进程间传输，仍有本地边界处理和 OpenMP 同步。下表列出有效 GB/s，按 F / R 给出。

| 线程 | baseline 五点模板 | 独立双数组流 |
|---:|---:|---:|
| 1 | 8.74 / 10.04 | 24.86 / 23.77 |
| 2 | 15.55 / 17.71 | 29.59 / 32.92 |
| 4 | 29.50 / 28.39 | 34.04 / 34.42 |
| 8 | 34.70 / 37.01 | 36.39 / 37.76 |

4 线程增至 8 线程，求解器吞吐量只提高约 18% 和 30%，双数组流约提高 7% 和 10%。相同核心数下，3072²、2×4 的 baseline 为 30.75 和 33.89 GB/s，独立流为 35.47 和 39.94 GB/s。与 1024² 同布局的 223.8 和 208.2 GB/s 流式结果相比，工作集变大使可用吞吐显著降低。大网格接近该读写模式的经验参照，支持带宽压力较大的判断。WSL 本次未暴露内存控制器 PMU，无法从这些数据证明 DRAM 已饱和，也不能排除线程不均衡的影响。

### 验证范围

求解与计时代码见提交 `3dc5022`。11 种布局共 3,960 组双时间层最大差 0，三个调度各在 2×4、4×2、3×2 下与串行四档收敛表逐字节相同。最细网格误差 5.68705×10⁻⁶，末阶 2.00016。独立 Python 参考最大差 5.55×10⁻¹⁶。两批共 24 个配置，360 次正式计时求解和 360 次分段求解的全场最大差均为 0，另有独立流、幽灵行交换和空屏障各 120 次。各次预热未计入。全部数据通过 [离线检查](../tests/hybrid_diagnostics.py)。未测试跨节点通信、混合专用 AVX2 行内核或新的物理边界条件。
