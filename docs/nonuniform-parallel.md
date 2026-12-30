# 非均匀网格的 OpenMP 与 MPI 验证

**2026-12-27 · H97～H98 · 代码 `23a3038`**　同一个热传导问题，按行分给线程或进程之后，哪些量必须保持不变？本轮要求每个节点的新旧温度都与串行一致，穿过进程交界的热量能解释每块区域的储热变化，全域热量变化能由四条外边界解释。

在 WSL2 单机上，4 种线程数、5 种进程数共完成 **16,290 次双层对照**，两层最大温度差均为 **0**。另对其中 **9,000 步** 逐步核算，最大全域累计热量残差为 **2.28 × 10⁻¹⁴**。详见[温度表](../evidence/nonuniform-parallel/consistency.csv)、[逐算例热量表](../evidence/nonuniform-parallel/balance.csv)和[验证日志](../evidence/nonuniform-parallel/validation.log)。

本节单独验证 OpenMP 和 MPI 两个入口的计算正确性。后续的 [MPI + OpenMP 混合实现](nonuniform-hybrid.md)复用这套分区、离散内核和双层验收，另做单机四核实测。

[后续性能对照](nonuniform-scale.md)增加了两个可配置优化。新构建默认启用连续权重，MPI 默认仍逐步检查错误。若要复核本节记录的原始内核，显式关闭 `HEAT2D_NONUNIFORM_PACKED` 和 `HEAT2D_NONUNIFORM_BATCH`。

## 从干净目录复现

在仓库根目录执行。使用 C++17、CMake ≥3.22、Ninja、OpenMP、带 C++ 编译支持的 MPI 和 Python 3 标准库。下面的脚本使用 `mpiexec -n`，需要至少 5 个可用 MPI 进程槽和最多 8 个 OpenMP 线程。本机为 GCC 13.3、Open MPI 4.1.6。运行目录下的 `audit` 保存复算结果。

```bash
set -e
b=build-nonuniform-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 4 --target nonuniform_scale_check heat2d_nonuniform heat2d_nonuniform_omp \
  heat2d_nonuniform_mpi nonuniform_tests nonuniform_balance \
  nonuniform_omp_tests nonuniform_mpi_tests
ctest --test-dir "$b" --no-tests=error --output-on-failure -R '^nonuniform_' -E '^nonuniform_hybrid_'
python3 -B scripts/nonuniform_parallel.py --build "$b" --out "$b/audit"
cat "$b/audit/consistency.csv"
```

要跑整个工程的回归，在上面的配置下再执行 `cmake --build build-nonuniform-par -j 6` 和 `ctest --test-dir build-nonuniform-par --no-tests=error --output-on-failure -j 18`。单独设置 `HEAT2D_OPENMP` 或 `HEAT2D_MPI` 为 OFF 可以去掉对应依赖。上面的对照脚本需要两者都启用。

### 先直接比较一个 DRNR 温度场

下列 14 × 11 节点的网格向左上角加密。左壁恒温 40，右壁与上壁对流，下壁指定向外温度梯度。参数含义和[串行入口](nonuniform.md)一致。`uniform` 指初温均匀，输出仍包含非均匀坐标。

```bash
set -e
b=build-nonuniform-par
args=(uniform 13 10 0.67 -0.38 17 0.0001 20 D:40 R:2:0 N:4 R:2:10)
"$b/heat2d_nonuniform" "${args[@]}" > "$b/serial.csv"
OMP_DYNAMIC=false OMP_NUM_THREADS=4 "$b/heat2d_nonuniform_omp" "${args[@]}" > "$b/omp.csv"
mpiexec -n 4 "$b/heat2d_nonuniform_mpi" "${args[@]}" > "$b/mpi.csv"
cmp "$b/serial.csv" "$b/omp.csv"
cmp "$b/serial.csv" "$b/mpi.csv"
```

同一编译环境下两次 `cmp` 都应无输出。复现脚本还会用串行 `limit` 返回的步长，核对 0、1、2、17、64 步的全场输出、`limit` 和 `verify` 共 7 组，并检查三个入口拒绝过大的时间步，4 个进程拒绝只有 3 行的温度场。跨平台或编译器优先看数值误差及独立物理残差。

## 三个入口如何共用一个公式

[按轴计算系数](../src/nonuniform.cpp) → [NonuniformStep](../src/nonuniform_step.hpp) → [OpenMP](../src/nonuniform_omp.cpp) 或 [MixedSlab::advance_nonuniform](../src/mixed_mpi.cpp)。[CLI](../src/nonuniform_cli.cpp) 共用初温、参数解析和解析解验收。控制体与步长推导见[串行说明](nonuniform.md)。

- **相同的物理离散。** 每次调用先沿两轴准备带时间步的系数，按全局坐标检查自由点单调性上限。`project` 在零步也会设置恒温点，`row` 同时处理内部、物理边界和角点。旧层只读，新层每个点只有一个写入者。
- **OpenMP。** [advance_nonuniform_omp](../include/heat2d/nonuniform_omp.hpp) 一次创建线程团队，`schedule(static)` 分配连续行。`omp for` 末尾隐式屏障保证整层都写完。线程各自交换两个私有指针，所有成功步数为奇数时，离开并行区后再交换一次 Field 的存储。没有分到行的线程同样参加屏障。遇到溢出，原子变量记录失败步号，比较当前步号可以避免快线程提前报告下一步异常时，慢线程错过一次成功换层。
- **MPI。** [MixedSlab](../include/heat2d/mixed_mpi.hpp) 分发和汇集两层温度。每个进程保留完整的两条坐标轴与系数，根进程负责 CLI 全局场。每次推进先核对步数、参数、边界类型和轴长，再广播根进程坐标逐点比较，任意进程不一致即共同拒绝。每一步用两次 [MPI_Sendrecv](../src/mpi_domain.hpp) 交换旧层的完整首末行，包括左右物理边界。用一次 `MPI_Allreduce` 汇总溢出标志，确认可继续后才换层。它引入了全局同步成本，值得在性能测试中单独计量。

输入参数被拒绝时两层均应原样保留。运行中若发生不可表示的温度，保留最后成功的当前层，另一层可能含部分写入。专项测试覆盖第一步和第二步出错。溢出测试用单独的边界条件，因此重新计算对应的稳定上限。

## 分区切口如何守恒

以热量测试的 7 × 5 节点和 4 个 MPI 进程为例，纵坐标依次为 0、0.16、0.22、0.49、0.75。`first` 指本进程第一条物理行在全局的编号。两条额外的幽灵行（halo）仅缓存相邻进程的旧数据。

| rank | 拥有的全局行 j | 需要的相邻行 | 纵向物理壁 |
|---:|---|---|---|
| 0 | 0、1 | 2 | 下壁 j=0 |
| 1 | 2 | 1、3 | 无 |
| 2 | 3 | 2、4 | 无 |
| 3 | 4 | 3 | 上壁 j=4 |

rank 1 只有一条物理行。它的本地存储下标为 1，全局下标为 2，所以行首指针要跳过一行 halo，纵向系数要取 `y[2]`。两侧间距是 0.06 和 0.27，控制体宽度为 0.165。若把这一行当成下壁，纵向导热系数和热容量都会出错。它的左右端点仍要处理真实的侧壁。两个发送使用同一行，两个接收落在不同的 halo 行。

[独立热量核算](../tests/nonuniform_heat.hpp) 从汇集后的两个时间层和原始坐标出发，以相邻点的中点重建各控制体。它不调用更新内核的宽度或权重函数。设 $w_i^x$ 为横向控制体宽度，切口下侧为行 $j$，则沿正 $y$ 方向的有符号功率为

$$
Q_{i,j\to j+1}=k w_i^x\frac{T_{i,j}^{n}-T_{i,j+1}^{n}}{y_{j+1}-y_j}.
$$

每段切口只记一次，上式给下侧区域计入流出，给上侧区域计入流入。对每个分区 $r$ 独立检验

$$
R_r=E_r^{n+1}-E_r^n+\Delta t\left(P_{r,\mathrm{wall}}^n+\sum_{\mathrm{cuts}}Q_{r,\mathrm{out}}^n\right).
$$

储热用 $(k/\alpha) w_i^x w_j^y T_{ij}$ 求和，外边界按真实面长积分。恒温端的热库补偿导热和相交自然面通量。全域核算只计外边界，所有分区交界的通量在全域相消。表中 `abs_cut_heat` 是各步各段 $\sum \Delta t |Q|$，用来确认确有跨区传热。它与边界净散热量含义不同。例如 4 进程 DRNR 取值为 53.2514，最大分区单步残差仅 $1.79\times10^{-15}$。这些是由温度重建的物理通量，未测 MPI 消息字节数。

## 验收范围与误差

[测试驱动](../tests/nonuniform_parallel.cpp) 对 OpenMP 取 1、2、4、8 线程，对 MPI 取 1～5 进程。每组分别完成以下检查。

1. 两张拉伸网格均有 9 列。第一张行数取 3 和工作单元数的较大值，第二张有 11 行。D、N、R 的 81 种排列各在相应单调性上限连续推进 0、1、2、7、16 步，每段后核对两层，共 810 对。MPI 只在各算例开始时分发一次，覆盖不均分和单行分区。
2. 使用与[串行热量表](../evidence/nonuniform/balance.csv)相同的显式坐标，$\alpha=0.5,\ k=2$。全绝热、NRRN、DRNR、NRDN、DNDR 各按上限的 80% 推进 200 步。每步对照两层并独立核算热量，共 1,000 对。仅 MPI 使用实际行分区，OpenMP 按一个共享区域核算。测试期间每步汇集仅用于验收，CLI 多步运行只在结束时汇集。
3. 额外检查步长越限、尺寸不匹配、温度溢出。多进程时再故意让一个进程持有不同横坐标、纵坐标、步数或边界参数，检查各进程都拒绝调用且双层不变。

| 验收量 | 观测最大绝对值，取近似值 | 要求 |
|---|---:|---:|
| 当前温度层、上一温度层相对串行 | 0、0 | 各 ≤ 10⁻¹² |
| 单点热量残差 | 1.10 × 10⁻¹⁵ | < 10⁻¹² |
| 分区单步热量残差 | 3.56 × 10⁻¹⁵ | < 10⁻¹² |
| 全域单步热量残差 | 3.28 × 10⁻¹⁵ | < 10⁻¹² |
| 每个算例从初始到任一步的累计残差 | 2.28 × 10⁻¹⁴ | < 10⁻¹¹ |

相同的内核也可能共享同一个离散错误，因此还用光滑解析解做联合细化。4 线程、4 进程的 `verify` 输出与[串行四级收敛表](../evidence/nonuniform/convergence.csv)一致。末级最大范数阶 1.9988，面积加权 $L_2$ 阶 2.0066。时间推进仍是一阶显式 Euler。

## 四问复盘

1. **实现了什么？** 按同一份非均匀坐标和边界参数，在线程或进程间分配温度行。
2. **为什么保留全局坐标？** 分区两端的系数取决于对侧间距，保留两轴可避免把切口错算成外壁。每个进程额外保存的几何与系数按两轴长度之和增长。
3. **改变需求应改哪里？** 若要减少通信等待，优先检查 `MixedSlab::advance_nonuniform` 的 halo 交换和逐步错误归约。若要混合并行，需要约定 MPI 线程级别、调用线程和收发缓冲区的寿命。
4. **如何验证？** 先看双层温差，再查有非零跨区通量时的分区热量残差、全域累计残差及解析解收敛阶。
