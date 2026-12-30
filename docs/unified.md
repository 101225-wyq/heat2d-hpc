# H17～H18 · MPI 向量化、幽灵行开销与统一强扩展

[实测结果与三种实现对照图](#实测结果) · [计时方法](#统一计时的口径) · [离线复算](#重跑与复核)

本实验在一台 Ryzen 9 8945HX 上运行。WSL2 Ubuntu 24.04，G++ 13.3，Open MPI 4.1.6，Windows 平衡电源模式。把同一差分格式放在串行、单进程多线程和多进程单线程三个执行环境中。结论限于本机共享内存通信，不外推到跨节点网络。

## 先确认数值正确性

从项目根目录用 Bash 执行。需要 x86-64、AVX2、G++、CMake ≥3.22、Ninja、Python 3、Open MPI 和 OpenMP。完整采集还需要 objdump、nm、Linux CPU 亲和性接口和 16 个可用 MPI 进程槽。图形依赖见项目科学计算环境。

```bash
set -eo pipefail
cmake -S . -B build-unified -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_SIMD=ON -DHEAT2D_OPENMP=ON \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror'
cmake --build build-unified -j 6
ctest --test-dir build-unified --no-tests=error --output-on-failure
mpirun -n 3 build-unified/heat2d_mpi --simd verify
python3 -B scripts/check_mpi.py build-unified
```

[验证日志](../evidence/unified/fields.log)主要回答三个问题。

1. **更新了正确的行吗？** [分区](../src/mpi_domain.hpp) 只划分内部行。前 ny%p 个 rank 多领一行。Scatterv 和 Gatherv 使用 double 个数作位移，跳过上下物理边界，保留左右边界。每步两次 Sendrecv 用不同标签交换首行和末行，MPI_PROC_NULL 方向的物理边界保持零。再调用一次局部单步核。即使 rank 只拥有一行，上下接收位置也不同。
2. **新内核改变了结果吗？** [入口](../src/mpi.cpp) 默认走 advance，加 --simd 后在推进前通过 [分派](../src/simd/dispatch.cpp) 选择 auto256。两者复用 [逐行循环](../src/sweep.hpp)，每次只走一步并交换双缓冲。下一个时间层需要刚更新的邻居，不能直接在子域上做多步串行分块。[C++ 测试](../tests/mpi_fields.cpp) 用非对称场，在首个分区末行施加扰动，与禁用向量化的标量实现比较。8 种宽度 × 3 种高度 × 5 种步数 × 3 条路径 × 6 档进程数共 2160 组，覆盖零步、奇偶步、单行、余数、向量尾部和计时路径。分别回收两个时间层的所有自有行，最大差 0。幽灵行是通信副本，不作为全局解回收。
3. **离散解能否逼近解析解？** [统一验证函数](../src/verify.hpp) 在单位正方形、零边界、α=1、Δt=h²/8、t=1/64 下对正弦模态检验最大误差与离散放大因子，观测阶须在 [1.9,2.1]。1、2、3、4、8 进程检查 N=16、32、64、128 个区间。16 进程跳过只有 15 个内点行的 N=16，检查其余三档。两条路径的误差表均与标量版对应各档一致，最细网格误差 5.68705e−6，末阶 2.00016。验证时将小规模全场广播给所有进程，不进入性能计时。[独立 Python 参考](../tests/cli.py) 用另一种加权公式检查 3 进程向量化 CLI 的 6 个脉冲或正弦算例，最大差不超过 5.56e−16，并检查拒绝不稳定步长。

## 统一计时的口径

[采集脚本](../scripts/unified_run.py) 对同一档位使用相同的 [非对称初值、步长](../include/heat2d/experiment.hpp) 和边界。n 是每轴内部点数，rx+ry=0.25。串行取单个 CPU，OpenMP 的线程与 MPI 的主计算进程使用相同的 CPU 列表。按 [WSL 同胞组](../evidence/unified/siblings.json) 每个可见核心只取一个逻辑 CPU，依次取 0、16、8、24、4、20、12、28、2、18、10、26、6、22、14、30 的前 p 个。进程编号与 CPU 顺序一一对应。此处只核对计算线程的绑定，未隔离宿主负载或 MPI 内部辅助线程。

- [串行和 OpenMP](../tools/omp_scale.cpp) 用 steady_clock，包含进入并行区、更新、交换和线程同步。OMP_DYNAMIC=false，显式单 CPU 位置列表，OMP_PROC_BIND=close，GOMP_SPINCOUNT=300000。保留原四种 OpenMP 和双数组流对照，主比较选上轮的 simd_local。
- [MPI](../tools/mpi_scale.cpp) 用 mpirun --bind-to none 启动，程序设置并核对每个 rank 的单 CPU 掩码。每次从相同局部初值开始，MPI_Barrier 后各自用 MPI_Wtime 计推进时间，按次 MPI_Reduce(MPI_MAX) 取最大值。初始化、分发、重置、起始屏障、计时归约、全场回收与对照、I/O 都在计时区外。计入逐步幽灵行交换。默认与向量化两条正式路径都不进行逐步读钟。
- 每组预热一次，轮换出场顺序各测 5 次，报告中位数和范围。不同 p 下交替先跑 OpenMP 或 MPI，依次执行。4 个 MPI 候选五轮不能完全平衡位置。加长复测倒转 8 和 16 的顺序并交换两种运行时先后，步数翻倍，另测串行基线。原始记录分别是 [local.csv](../evidence/unified/local.csv) 和 [ranks.csv](../evidence/unified/ranks.csv)。第二批在 [confirm](../evidence/unified/confirm/)。
- 提前选定同批串行 auto256_blocked8 作工程基准，主图的 S = 基准中位秒数 / 候选中位秒数，效率 E = S/p。另列未分块 auto256 的比值 vs_plain_serial，用于分辨单执行单元开销和时间分块收益。要隔离 MPI 向量化，只比较同 p 下 mpi 和 mpi_simd。指令与环境见 [反汇编](../evidence/unified/instructions.txt) 和 [编译记录](../evidence/unified/environment.txt)。默认的本地更新已生成 128 位 SSE2，两种 MPI 入口与串行使用相同的 256 位 auto256 目标文件作为宽向量路径。保留严格浮点次序，禁用 fast-math 和 FMA 收缩。

## 如何读取通信开销

[统计脚本](../scripts/unified_report.py) 按每次测量、每个 rank 复核 MPI_MAX、行数、CPU、轮换位置、有限用时、场误差及分段之和。

1. profile 独立跑向量化求解，每步分别累加两次 Sendrecv 和局部推进时间。取 5 次最大总耗时排序居中的那一次，再取该次最慢 rank 的对应分量。总时间扣除两段后记为 other，主要涉及计时、循环等开销。各分量始终来自同一次、同一进程，不能把不同 rank 的最大分段耗时相加。另列各次最慢 rank 通信占比的中位数与范围。
2. halo 对照使用同样的分区和消息大小，固定带 rank 标记的首末行，连续执行 512 轮双向交换。计时后逐元素检查两侧幽灵行。给出 5 次最大进程时间的中位数除以 512。每步跨进程发送的逻辑载荷合计为 2(p−1)(n+2)×8 B，边界的空消息不计。单进程仍调用 MPI_PROC_NULL，实际跨进程载荷为零。
3. Sendrecv 内的时间含邻居到达差、同步与调度。halo 重用固定地址，profile 交替两块场且中间有计算。两者相减不能直接得到纯等待或网络延迟。带计时与常规求解的时间比见 profile_to_regular。计时噪声会使它小于 1。

## 重跑与复核

主测对每个网格使用 1、2、4、8、16 个执行单元，复测只比较 8、16。完整采集复用上一轮的 16 核、每核两个可见逻辑 CPU 的分组方案，所有计时避开同胞竞争，另一个逻辑 CPU 不参与。小机器可减少进程数验证单个算例，也可离线审计。运行前用 Windows 的 powercfg.exe /GETACTIVESCHEME 查实电源模式，下面的 power 只写入记录，不切换模式。避免同时编译或运行其他重负载。

```bash
set -eo pipefail
out=build-unified/run-$(date +%Y%m%d-%H%M%S)
power='Windows Balanced'
python3 -B scripts/unified_run.py build-unified "$out" --power "$power"
python3 -B scripts/unified_report.py "$out"
~/.venvs/science/bin/python -B scripts/unified_plot.py "$out"
python3 -B scripts/unified_run.py build-unified "$out/confirm" --confirm --power "$power"
python3 -B scripts/unified_report.py "$out/confirm" --confirm
```

只从归档原始值生成汇总与主测图不需要 MPI 环境。下列命令复算四份 CSV 并检查一致性。

```bash
set -eo pipefail
mkdir -p build-unified
tmp=$(mktemp -d build-unified/check.XXXXXX)
cp -r evidence/unified/. "$tmp/"
python3 -B scripts/unified_report.py "$tmp"
python3 -B scripts/unified_report.py "$tmp/confirm" --confirm
for f in summary.csv phases.csv confirm/summary.csv confirm/phases.csv; do
    cmp "evidence/unified/$f" "$tmp/$f"
done
~/.venvs/science/bin/python -B scripts/unified_plot.py "$tmp"
```

[数据测试](../tests/unified_records.py) 用临时 CSV 破坏记录，验证重复、缺 rank、绑核、分区、非有限值、全场超差、最慢耗时和阶段和异常会被拒绝。另启动含余数的小网格实测。调试消息异常时先复现三进程小例，核对 counts、offsets、上下邻居、消息标签和本地首末行。计时异常时先按 n、p、variant、repeat 选出全部 rank，重新取 max(seconds)，再核对批次的中位数。

## 借鉴与差异

- [CSC 热方程的两次 Sendrecv](https://github.com/csc-training/mpi-introduction/blob/1c2834314d9af7a240988fd626e8e9abdcf36b26/heat-equation/cpp/solution/core.cpp#L8-L27) 用于核对行宽与双向标签。Heat2D 还测试不均匀分区和单行子域。
- [LLNL LULESH 主循环](https://github.com/LLNL/LULESH/blob/3e01c40b3281aadb7f996525cdd4a3354f6d3801/lulesh.cc#L2731-L2771) 可用于复习先同步、按 rank 计时，再用 MPI_MAX 归约。其[源码许可](https://github.com/LLNL/LULESH/blob/3e01c40b3281aadb7f996525cdd4a3354f6d3801/lulesh.cc#L94-L143)为 BSD 三条款加附加声明。
- [HPCG 的分段累计](https://github.com/hpcg-benchmark/hpcg/blob/114602d458d1034faa52b71e4c15aba9b3a17698/src/CG.cpp#L133-L141)与[进程间汇总](https://github.com/hpcg-benchmark/hpcg/blob/114602d458d1034faa52b71e4c15aba9b3a17698/src/ReportResults.cpp#L58-L66)可用于理解阶段统计。HPCG 的对象是共轭梯度方法，Heat2D 单独记录的是邻域交换。均仅对读实现思路，未复制代码或运行上游，现阶段没有本地复现依赖。

## 实测结果

主测和加长复测使用相同的两份二进制文件，在各自环境记录里保存 SHA-256。主测 480 次正式求解，复测 210 次。另有 105 次分段求解，所有求解全场最大差均为 0。105 组纯交换通过幽灵行载荷检查，105 组双数组流也通过精确核对。统计均不含预热。

![三档网格的串行、OpenMP、MPI 强扩展和分段计时](../evidence/unified/unified.png)

上图展示主测。下半图是按总时间中位数挑出的实测样本中最慢 rank 的构成。以下两表固定为 16 个执行单元，串行始终只用一个核心。时间均为 5 次的中位毫秒。OpenMP 选 simd_local，MPI 默认和 MPI SIMD 使用相同的分区与通信代码。两种 MPI 路径每步均调用一次局部推进函数，比较对象是本次同构建的默认宽度路径，不使用历史二进制时间。

| n / 步数 | 分块串行 | OpenMP | MPI 默认 | MPI SIMD | 同进程向量化加速 | MPI SIMD 相对串行 | MPI 效率 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1024 / 192 | 194.73 | 26.73 | 45.85 | 30.96 | 1.48× | 6.29× | 39.3% |
| 2048 / 48 | 183.68 | 48.46 | 52.41 | 48.79 | 1.07× | 3.76× | 23.5% |
| 3072 / 24 | 200.43 | 107.43 | 93.98 | 92.27 | 1.02× | 2.17× | 13.6% |
| 1024 / 384 | 395.01 | 46.17 | 84.60 | 61.04 | 1.39× | 6.47× | 40.4% |
| 2048 / 96 | 349.08 | 114.06 | 94.68 | 81.44 | 1.16× | 4.29× | 26.8% |
| 3072 / 48 | 402.85 | 216.49 | 189.96 | 189.94 | 1.00× | 2.12× | 13.3% |

完整中位数、范围及效率见[主测](../evidence/unified/summary.csv)和[长测](../evidence/unified/confirm/summary.csv)。以下为另外计时的 MPI SIMD 分段样本。交换包含等待，每步的交换时间是最慢 rank 整段累计值除以步数。最后一列是独立重复 512 轮交换所得每轮时间。

| n / 步数 | 交换 ms | 计算 ms | 样本交换占比 | 5 次占比范围 | 交换 μs/步 | 纯交换 μs/轮 |
|---|---:|---:|---:|---:|---:|---:|
| 1024 / 192 | 14.74 | 15.78 | 48.3% | 48.3～70.0% | 76.8 | 38.4 |
| 1024 / 384 | 27.33 | 28.99 | 48.5% | 33.5～62.4% | 71.2 | 35.8 |
| 2048 / 96 | 23.24 | 47.89 | 32.7% | 32.7～59.7% | 242.1 | 40.2 |
| 3072 / 48 | 94.38 | 94.58 | 49.9% | 5.4～49.9% | 1966.3 | 45.0 |

完整分段、其余计时开销和各进程均值见[主测](../evidence/unified/phases.csv)和[长测](../evidence/unified/confirm/phases.csv)。以 3072²、48 步为例，16 进程第 4 次的 rank 13 总耗时最大。该样本的 49.9% 是这组五次中最高的占比，五次占比本身的中位数为 32.3%。单看这一次，不能判断有一半时间在搬运数据。独立交换每轮约 45 μs，而同一消息尺寸在求解中可达毫秒量级，后续应优先排查各 rank 到达时间差与调度波动。

### 选择进程数和实现时的依据

- **1024²**　8 进程主测由 45.58 降到 27.89 ms，纯向量化约 1.63×。16 进程减少了每个进程的行数，却把主测每步总发送量从 114912 B 增加至 246240 B。分段样本中计算从 20.42 降至 15.78 ms，交换从 7.72 增至 14.74 ms。主测 8 进程比 16 进程快，长测时 8 与 16 进程分别为 71.02 与 61.04 ms，顺序反转。在 16 个执行单元下，两批 OpenMP 均较快。
- **2048²**　16 个执行单元的主测 OpenMP 与 MPI SIMD 分别为 48.46 和 48.79 ms，范围 40.44～52.99 与 43.34～54.28 ms 重叠。长测 OpenMP 范围扩大到 86.32～220.48 ms，MPI SIMD 为 76.67～88.20 ms。保留两批记录，不将长测优势写成稳定排序。
- **3072²**　16 个执行单元时，两批 MPI SIMD 均比对应 OpenMP 快。不过长测 MPI 默认与 MPI SIMD 几乎持平，约 0.02 ms 的差距远小于组内波动。两种并行方式都与优化串行只相差约两倍，提升向量宽度不足以进一步扩大差距。
- **单执行单元**　1024²、2048²、3072² 主测的未分块串行为 196.78、284.05、322.00 ms。OpenMP 单线程为 187.57、256.18、297.32 ms，MPI SIMD 单进程为 194.88、275.28、277.31 ms。相对于未分块串行的观测差约为 −4.7%、−9.8%、−7.7% 和 −1.0%、−3.1%、−13.9%。数值同时受内存布局、热状态、批次顺序和宿主负载影响，不能从负差值推出并行运行时有负开销。MPI 启动和结果汇总也不在计时区间内。

## 构建与检查器记录

[完整 Release 53/53](../evidence/unified/release.log)、[关闭 SIMD 的 OpenMP 与 MPI 回归 23/23](../evidence/unified/portable.log)、[MPI 与 SIMD 的 ASan、UBSan 构建 31/31](../evidence/unified/sanitizers.log)。本次检查器构建未启用 OpenMP，关闭 LeakSanitizer 的进程退出检查，不涵盖 MPI 运行时泄漏检测。

```bash
cmake -S . -B build-mpi-san -G Ninja -DHEAT2D_MPI=ON -DHEAT2D_SIMD=ON \
  -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_FLAGS_DEBUG='-O1 -g -fno-omit-frame-pointer -Wall -Wextra -Wpedantic -Werror -fsanitize=address,undefined -fno-sanitize-recover=all'
cmake --build build-mpi-san -j 5
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 \
  ctest --test-dir build-mpi-san --no-tests=error --output-on-failure
```
