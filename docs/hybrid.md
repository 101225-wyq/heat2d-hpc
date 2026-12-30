# MPI + OpenMP 混合并行

在一台机器上固定 8 个核心，分给 8 个 MPI 进程、2 个进程各 4 线程，还是一个 8 线程的 OpenMP 进程？本实验保持五点模板、初值、步数和双精度一致，分别检查数值和推进时间。

后续实验见[通信等待、线程同步和内存带宽](hybrid-wait.md)、[缓存局部性和线程分工](hybrid-balance.md)、[自适应选择 V1](hybrid-adaptive.md)与[固定组合版和 V2 对照](hybrid-selection.md)。本页记录混合入口的原版实现及其 8 核实验。省略 `--schedule` 仍使用此实现。

## 从一个分区交界处的脉冲开始

使用 WSL2 Ubuntu 24.04 普通用户，在项目根目录运行。实测 G++ 13.3、CMake 3.28.3、Ninja、Open MPI 4.1.6、OpenMP 4.5、Python 3.12。仅当 MPI 和 OpenMP 同时启用时才生成 `heat2d_hybrid`。下列命令适用于 Open MPI。

```bash
cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build build-hybrid -j 8
ctest --test-dir build-hybrid -R '^hybrid_' --no-tests=error --output-on-failure
mpirun --bind-to none -n 3 build-hybrid/heat2d_hybrid --threads 2 pulse 4 1 0.0078125
mpirun --bind-to none -n 3 build-hybrid/heat2d_hybrid --threads 2 verify > build-hybrid/hybrid.csv
cmp build-hybrid/hybrid.csv evidence/convergence.csv
```

第一例有 5×5 个节点，3 个内部行各归一个进程。脉冲在进程 1 的唯一内部行。一步后中心为 0.5，上、下两个邻点各为 0.125，分别位于进程 0 和 2。两个线程中有一个分不到行，仍要通过屏障。这个小例子同时检查跨进程传热和空闲线程同步。

`--threads T` 指定每个进程的正整数线程数，命令行上限为 1024，实际以可用资源为准。省略后续参数时检查两组矩形网格。还支持 `sine N STEPS DT` 和 `NX NY STEPS REPEATS`。前者的 N 表示每轴区间数，后者的 NX、NY 表示内部点数。进程数不得超过内部行数。计时模式对每次结果做全场校验，预热不写入 CSV。混合入口目前固定使用阻塞交换和普通行内核，`--simd`、`--exchange` 保留给 `heat2d_mpi`。

## 数据走向与同步

1. [MPI 驱动](../src/mpi.cpp) 复用原有初值、稳定性检查、计时和输出。编译时选定内核，原有纯 MPI 入口仍使用 `MPI_Init`。
2. [分区](../src/mpi_domain.hpp) 按整行分配。7 个内部行在 3 个进程上分成 3、2、2 行，各进程各留两条幽灵行保存相邻进程的旧值。上下物理边界对应 `MPI_PROC_NULL`。
3. [混合推进](../src/mpi_hybrid.hpp) 用 `MPI_Init_thread` 请求 `MPI_THREAD_FUNNELED`，经所有进程确认后进入计算。主线程在整个时间循环外创建一次 OpenMP 线程组。每步只有调用 MPI 初始化的线程使用两次 `MPI_Sendrecv`，随后显式同步，所有线程从当前层重新取得指针。
4. `omp for schedule(static)` 只写本进程拥有的行，行内调用原有 [update_row](../include/heat2d/solver.hpp)。循环末隐式屏障使所有读写完成。主线程交换两个缓冲，再负责下一步通信。其他线程直到下一次通信后的屏障才接触场，最后一步由并行区结束同步。若把换指针移给任意线程或在屏障前缓存场指针，就需要重新检查依赖。
5. 各进程返回后只汇总拥有的行。运行库实际提供的线程数若与请求不符，程序报错退出。测试中的 `--bind-to none` 便于在小算例上调度，正式计时另行固定每个进程与线程的 CPU。

对照阅读 [Open MPI 4.1 的线程级别](https://www.open-mpi.org/doc/v4.1/man3/MPI_Init_thread.3.php)、[OpenMP master](https://www.openmp.org/spec-html/5.0/openmpse24.html) 和 [pmodels 教学算例](https://github.com/pmodels/mpi-tutorial-examples/blob/bf9b4315a8c82bb01412fe7d6e72e633a8f9f545/threads/stencil_funneled.c#L102-L153)。上游按二维块交换四向数据，这里只交换上下两行。仅作源码对照，未复制或运行上游。

## 怎样核对数值

- [双缓冲测试](../tests/hybrid_fields.cpp) 覆盖 1×2、2×1、2×4、3×2 四种进程数与线程数组合。每种含 3 个列宽、4 个行数、5 种推进方式，共 240 组。用非对称初值并在第一块末行叠加扰动，检查指针奇偶、当前层和上一层，包含 7 步后续算 11 步。两层与串行的最大绝对差均为 0。
- [独立 Python 基准](../tests/cli.py) 用另一种加权公式逐点核对 6 个小算例，最大差 5.55×10⁻¹⁶。另检查非法线程数、线程受限、进程过多、未知选项和不稳定时间步。允许的数值误差为 10⁻¹²。
- [四档收敛](../evidence/hybrid/convergence.csv) 在相同终止时刻 1/64 与解析解及离散放大因子对照。N=128 时最大误差 5.68705×10⁻⁶，末阶 2.00016。本机表格与串行逐字节相同。跨工具链复现请以误差和阶次检查为准。
- 失败时运行 `ctest --test-dir build-hybrid -R '^hybrid_' -V`。若线程数不足，检查 `OMP_THREAD_LIMIT` 和可用资源。若只有分区边缘错误，先用上面的单行脉冲核对交换方向、屏障和缓冲层。

## 固定 8 核的实验方法

```bash
# 只读已有原始数据，复算中位数和范围
python3 -B scripts/hybrid.py evidence/hybrid > build-hybrid/replay.csv
cmp build-hybrid/replay.csv evidence/hybrid/summary.csv

# 重新采集。请将电源模式替换成本机实测，输出目录须尚不存在
python3 -B scripts/hybrid.py build-hybrid/new-run --build build-hybrid \
  --power 'Windows Balanced' > build-hybrid/new-summary.csv
```

[脚本](../scripts/hybrid.py) 的采集端需要 Linux、至少 8 个可用核心、taskset、GCC/libgomp 和 Open MPI。按拓扑从每个核心选一个逻辑 CPU。串行只用第一个 CPU。各并行组使用同一组 8 个 CPU，按 rank 切成互不相交的集合。多线程时用显式 `OMP_PLACES`，逐个核对运行库报告的线程编号和 CPU。单线程进程用 taskset 限制到单一 CPU。脚本遇到不匹配会停止。

每轮按相同的非对称场重置，先预热一次，再独立推进五次。MPI 在计时前同步，用各进程推进耗时的最大值。计时包含线程组创建、必要通信和同步，排除启动器、场初始化、汇总与误差校验。第二轮反转各规模内的执行顺序。两档各更新 201,326,592 个内部点。普通编译器自动向量化允许，未开启专用 AVX2、时间分块或通信重叠。首版报告使用的优化内核和线程数不同，不跨批计算加速比。

[原始记录](../evidence/hybrid/raw.csv) · [中位数与范围](../evidence/hybrid/summary.csv) · [编译选项和环境](../evidence/hybrid/environment.txt) · [数值检查](../evidence/hybrid/validation.log)

## 两种执行顺序的结果

2026-12-26，求解内核提交 `0356930`。Ryzen 9 8945HX，WSL2，Windows 平衡电源模式，逻辑 CPU 0、2、4、6、8、10、12、14。表中是五次耗时的中位数，单位 ms。1024² 推进 192 步，2048² 推进 48 步。共 140 次正式求解，全场相对串行最大绝对差均为 0。

| 入口 | 进程 × 每进程线程 | 1024² 正序 | 1024² 反序 | 2048² 正序 | 2048² 反序 |
|---|---:|---:|---:|---:|---:|
| 串行 | 1 × 1 | 309.30 | 308.08 | 331.57 | 343.52 |
| 纯 OpenMP | 1 × 8 | 44.47 | 40.16 | 63.67 | 56.08 |
| 混合入口 | 1 × 8 | 38.95 | 43.73 | 56.49 | 63.63 |
| 混合入口 | 2 × 4 | 48.24 | 50.25 | 76.62 | 72.12 |
| 混合入口 | 4 × 2 | 53.93 | 70.55 | 68.47 | 66.43 |
| 混合入口 | 8 × 1 | 43.00 | 68.76 | 69.35 | 65.57 |
| 纯 MPI | 8 × 1 | 42.94 | 45.25 | 75.25 | 65.67 |

**在这台机器上，优先尝试纯 OpenMP。** 真正同时使用多个进程和多个线程的 2×4、4×2，在两档、两轮中都慢于同批纯 OpenMP。1024² 时 2×4 用 48.24、50.25 ms，纯 OpenMP 用 44.47、40.16 ms。减少进程数能减少分区接口，同时增加进程内同步。现有总耗时无法单独确定哪一项开销占主导。

1×8 只使用一个进程，没有跨进程数据流量。两档正序它最快，反序则纯 OpenMP 最快。8×1 同样是对照组，各进程没有线程间分工。不能把任一端点当成多进程多线程的加速证据。两批实验只能反映本机波动，尚未验证跨节点扩展或混合版专用 SIMD。

**计时脚本的纠错。** 初测时脚本虽检查了 CPU 位置，却漏传了准备好的子进程环境。初测未计入表格。修复后 [回归测试](../tests/hybrid_records.py) 检查实际传递的环境参数、错误绑核、缺失或重复样本、布局、非有限计时和超限误差。另用故意冲突的父进程环境跑过七种小规模布局，再按完整协议重新采集两轮。

## Debug 检查

以下检查覆盖新入口的数组访问和未定义行为。禁用了退出时的泄漏检查，未做数据竞态检测。

```bash
cmake -S . -B build-hybrid/san -G Ninja -DCMAKE_BUILD_TYPE=Debug \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DCMAKE_EXE_LINKER_FLAGS=-no-pie \
  -DCMAKE_CXX_FLAGS_DEBUG='-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -fno-pie'
cmake --build build-hybrid/san --target heat2d_hybrid hybrid_fields hybrid_diagnose hybrid_balance \
  hybrid_adaptive adaptive_fields adaptive_policy -j 6
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 \
  ctest --test-dir build-hybrid/san -R '^hybrid_' --no-tests=error --output-on-failure
```
