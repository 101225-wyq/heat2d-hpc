# Heat2D 本地复现与源码导读

可选实验见[缓存](cache.md)、[统一强扩展](unified.md)、[MPI 通信重叠](overlap.md)和[混合并行](hybrid.md)。
Windows 用户可用 `wsl -d Ubuntu-24.04` 进入 Ubuntu。请进入当前克隆或解压的源码根目录。安装依赖后可离线运行当前版本的测试和存档回放，旧版本采集条件见[复现范围](evidence.md#snapshot-scope)。

## 前提

实测为 64 位 WSL2 Ubuntu 24.04、G++ 13.3、CMake 3.28.3、Ninja 1.11.1、OpenMP 4.5、Open MPI 4.1.6、Python 3.12。基础构建需 C++17、CMake ≥3.22、Ninja。串行求解与收敛检查不依赖 Python。完整配置需要 OpenMP、MPI 开发文件和 Python 3.10+。使用 [CI 驱动](ci.md)核对测试数量和实际执行项。

```bash
g++ --version
cmake --version
ninja --version
mpirun --version
PY="${PYTHON:-python3}"
"$PY" -c 'import numpy, matplotlib; print(numpy.__version__, matplotlib.__version__)'
```

图表与自动计时使用本地科学计算环境，实测 NumPy 2.5.5、Matplotlib 3.11.2。其他环境将 PY 指向已装这两个库的解释器。用普通用户启动 MPI。下列示例的输出文件均位于构建目录，重跑验证会覆盖同名 CSV 和图。若要保留旧结果，请换新目录。

## 一、串行复现

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Debug
cmake --build build -j 6
ctest --test-dir build --output-on-failure --no-tests=error
./build/heat2d
./build/heat2d_solve pulse 4 1 0.0078125
./build/heat2d_solve verify build/validation
cat build/validation/convergence.csv
"$PY" scripts/plot.py build/validation
```

- 本机串行测试 85 项，包括 5 项[时间步与初温](transient.md)、 5 项[强连接位置与长度](geometry.md)、 5 项[首扫成本预测](cost.md)、 4 项[双阈值与扫线方向](tune.md)、 5 项[预条件器自动选型](selector.md)、 5 项[可变块长与连续加密](variable.md)、 5 项[自适应分块与位置对照](pair.md)、 9 项[双向组合与块预条件验证](dual.md)、4 项[多材料和体热源验证](material.md)、4 项[隐式推进验证](implicit.md)、5 项[显隐式性能对照与预条件验证](accuracy.md)及 4 项[加密方向与纵向线预条件验证](direction.md)。其中 15 项独立对照、收敛与记录检查需要 Python 3.9+，未检测到时串行测试为 70 项。[heat2d_nonuniform](nonuniform.md) 支持按轴加密的矩形网格，可复核显式步长、解析解与边界热量。[heat2d_mixed](mixed.md) 支持四边独立指定 D、N、R，附恒温端收支和独立矩阵复算。[heat2d_robin](robin.md) 用 `limit` 返回对流边界的步长上限，`uniform` 输出温度场，`verify` 复算瞬态解析误差和收敛阶。独立的 [heat2d_neumann](neumann.md) 支持四边恒定外法向梯度。heat2d 保留原始 4×3 编号练习。heat2d_solve 接受 `pulse|sine N steps dt`，打印全场 i,j,u，可用重定向保存。N 是每轴区间数（2～8192），steps 是非负整数，dt 是正数。pulse 在 (⌊N/2⌋,⌊N/2⌋) 置 1，奇数 N 时取中心偏左上位置。单位方形、无量纲扩散系数 1、无热源、四边固定 0。接口不处理非零边界或材料分区。
- `verify` 不给目录时只向终端输出四档误差；给目录则生成 convergence.csv、最细网格的 field.csv。见 [图表检查](plot.md)。预期脉冲与误差数据分别见 [pulse.csv](../evidence/pulse.csv) 和 [convergence.csv](../evidence/convergence.csv)。
- 负例 `./build/heat2d_solve pulse 4 1 0.02` 应报告 unstable time step 并返回非零。该命令只用来排错。若 CSV 缺行，先核实退出状态、磁盘空间和 N 的含义，勿继续使用旧图。

## 二、OpenMP 与 MPI 干净构建（关闭 SIMD）

选择新的构建目录以排除旧缓存。两个并行选项默认关闭，均可单独开启。完整 CTest 包含 5 进程的算例。进程槽不足时可使用[验证脚本](ci.md)的 `full` 配置允许 Open MPI 超额分配，仅用于正确性检查。

```bash
cmake -S . -B build-release -G Ninja -DCMAKE_BUILD_TYPE=Release -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON
cmake --build build-release -j 6
ctest --test-dir build-release --no-tests=error --output-on-failure
build-release/heat2d_solve sine 8 17 0.001 > build-release/serial.csv
OMP_NUM_THREADS=4 build-release/heat2d_omp sine 8 17 0.001 > build-release/omp.csv
mpirun -n 3 build-release/heat2d_mpi sine 8 17 0.001 > build-release/mpi.csv
cmp build-release/serial.csv build-release/omp.csv
cmp build-release/serial.csv build-release/mpi.csv
```

本机 Linux 该配置应发现 359 项测试（混合边界的 5 个大测试拆为 20 个，6 项覆盖[不可变算子](material-operator.md)，17 项覆盖[物理端行与系数复用](material-wall.md)，16 项覆盖[材料归约与负载分析](material-reduce.md)，12 项覆盖[多材料显式并行](material-parallel.md)，5 项覆盖[时间步与初温](transient.md)，5 项覆盖[强连接位置与长度](geometry.md)，5 项覆盖[首扫成本预测](cost.md)，4 项覆盖[双阈值与扫线方向](tune.md)，5 项覆盖[预条件器自动选型](selector.md)，5 项覆盖[可变块长与连续加密](variable.md)，5 项覆盖[自适应分块与位置对照](pair.md)，9 项覆盖[双向组合与块预条件](dual.md)，4 项覆盖[纵向线预条件和方向对照](direction.md)，5 项覆盖[相同精度对照和预条件器](accuracy.md)，4 项覆盖[后向 Euler 与 PCG](implicit.md)，4 项覆盖[多材料与体热源](material.md)，9 项覆盖[非均匀网格混合并行及基准回放](nonuniform-hybrid.md)，2 项为[非均匀网格性能回放和实际规模热量检查](nonuniform-scale.md)，11 项覆盖[非均匀网格 OpenMP 和 MPI](nonuniform-parallel.md)，86 项覆盖[混合边界联合并行](mixed-hybrid.md)、[通信重叠](mixed-overlap.md)、[分段通信进展](mixed-progress.md)、[低开销策略](mixed-light.md)、[小网格等待分析](mixed-tail.md)、[进程和线程绑定](mixed-pin.md)、[分步追踪](mixed-wave.md)、[双线程同步](mixed-barrier.md)、[独立计算段采样](mixed-cpu.md)、[来宾中断和宿主计数](mixed-irq.md)、[切口和水平边界对照](mixed-factor.md)、[切口完成及屏障等待](mixed-cut.md)、[固定轮询和内外侧移交](mixed-split.md)、[接收确认和屏障到达](mixed-arrival.md)、[相邻步追踪和双线程同步](mixed-handoff.md)与[连续 16 步和发送顺序](mixed-onset.md)，另有 69 项覆盖原零温混合并行，含[短算例预算](hybrid-budget.md)、[两步分块](hybrid-stability.md)、[四步分块](hybrid-tail.md)、[逐轮诊断](hybrid-rounds.md)、[调度频率测试](hybrid-cadence.md)、[八步调整时点](hybrid-front.md)、[进程与线程换位](hybrid-position.md)、[慢轮恢复实验](hybrid-recovery.md)、[独立 MPI 作业对照](hybrid-isolation.md)、[热身成本对照](hybrid-warmup.md)、[批量求解对照](hybrid-batch.md)和[初值分发](hybrid-init.md)），两个 cmp 均无输出。跨编译器时优先比较数值，最大绝对差限值为 1e−12。执行 `ctest --test-dir build-release -V -R cli_reference` 可看到独立 Python 基准逐项误差。[混合边界 MPI 入口](mixed-parallel.md)允许最多 N+1 个进程，原零温 MPI 入口的进程数必须 ≤ N−1，进程槽不足先检查 `nproc` 与 Open MPI 配置。无 MPI 时先关闭该选项，不能计入 MPI 验收。若异常超时，单独运行相应后端，检查 MPI 消息与 OpenMP 线程配额。

## 三、性能实验

回归通过后按 [计时说明](bench.md) 操作。本次数据采用以下配置。在已有 raw.csv 上重跑会报错，另选输出目录。若只复画已有数据，可复制 evidence/scaling/raw.csv 到新目录后对其运行 plot。

```bash
"$PY" scripts/bench.py run build-release build-release/scaling --sizes 1024 2048 --steps 60 --workers 1 2 4 8 16 --repeats 5
"$PY" scripts/bench.py plot build-release/scaling
```

这里的规模按内部点数计算。正式采集需至少 16 个可绑定的核心。较小机器减小 workers，另行标注实验条件。时间不设固定达标线，先检查每条记录的全场差，再读汇总与区间。

## 四、沿数据流读源码

1. [网格](../src/grid.cpp) 用左上原点，i 向右，j 向下。j × cols + i 把二维坐标映射到一维存储。边界检查放在坐标仍有符号时。
2. [场](../include/heat2d/field.hpp) 用两块等长 vector。调用方通过 set_inside 设初值。内核读 current，写 next，最后交换存储。热循环跳过边界，保持两层物理边界为零。指针接口不做边界检查，每步须重新取指针，禁止把幽灵行当内点。
3. [初值与输出](../include/heat2d/case.hpp) → [命令行](../src/solve.cpp) → [系数与循环](../src/solver.cpp) → [五点模板](../include/heat2d/solver.hpp)。对 u_t = α(u_xx + u_yy)，记 rx = αΔt/Δx²，ry = αΔt/Δy²。新值等于旧中心乘 (1−2rx−2ry) 加左右和乘 rx、上下和乘 ry。要求 rx+ry ≤ 1/2，确保各权非负。稳定不保证误差足够小。
4. [收敛测试](../src/verify.hpp) 的初值 sin(πx)sin(πy) 在 t 时的解析幅值为 exp(−2π²t)。全部节点取最大绝对误差 E。四档都到 1/64，步长为 1/(8N²)，相邻阶 log₂(E粗/E细)。空间中心差分二阶、时间前向欧拉一阶，沿 Δt ∝ h² 加密时预期总体二阶。另将单步离散幅值 1−sin²(π/(2N)) 的步数次幂与解析幅值之差作为交叉检查。
5. [OpenMP](../src/openmp.cpp) 复用 update_row，按行静态分工。for 结束先等所有写入，single 中一个线程交换场，随后再次同步。对比 [MPI 图与流程](mpi.md)，后者需要传输边缘行。两者都不能读取本步刚写入的邻居。
6. [独立小网格检查](../tests/cli.py) 用 Python 二维列表和另一种加权写法逐点比较三个外部程序。调整物理模型前先改手算或解析基准，再改实现、核对收敛，最后重做串并行测试。计时算例的密集初场单独在 [experiment.hpp](../include/heat2d/experiment.hpp) 定义。

工程回归只代表所测输入。修改步长后，应确认所有后端都推进到相同终止时刻。
