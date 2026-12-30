# H12～H13 · SIMD 与工作集实验

2026-12-24，WSL2 Ubuntu 24.04，Ryzen 9 8945HX，G++ 13.3，Release，单进程单线程绑定逻辑 CPU 0。原版已自动向量化为 128 位。主表以原版为基准，报告的加速比为原版耗时除以候选耗时。默认构建和求解入口保持原版。推荐在这台机器上优先试 `auto256`，长时间推进大网格时再试 `auto256_blocked8`。

## 先构建并检查

从项目根目录使用 Bash。对照实验需要 Linux x86-64、AVX2、G++、CMake ≥3.22、Ninja、objdump、Python 3。下列完整回归还需要 OpenMP 和 MPI。可以关闭并行选项只测串行。不要全局加 `-march=native`、LTO 或 fast-math，否则会改变对照组。

```bash
cmake -S . -B build-simd -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_SIMD=ON -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DHEAT2D_COUNTERS=ON \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror'
cmake --build build-simd -j 6
ctest --test-dir build-simd --no-tests=error --output-on-failure
build-simd/heat2d_solve --kernel auto256_blocked8 sine 12 11 0.001
for v in baseline scalar auto256 avx2 blocked8 avx2_blocked8 auto256_blocked8; do
    build-simd/heat2d_solve --kernel "$v" verify > "build-simd/$v.csv" || exit 1
    cmp evidence/convergence.csv "build-simd/$v.csv" || exit 1
done
```

`verify` 的 N 是每边区间数。用单位正方形、零 Dirichlet 边界、α=1 和正弦模态，取 Δt=h²/8，统一推进至 t=1/64。除全场解析解误差外，还用离散模态的放大因子检查误差，限差 1e−12，观测阶要求在 [1.9,2.1] 内。本机七份 CSV 与[原收敛表](../evidence/convergence.csv)逐字节相同，最细网格最大误差 5.68705e−6，最后两阶 2.00063、2.00016。跨编译器或数学库时先看数值容差和收敛阶，字节一致仅作本机额外检查。

- [C++ 回归](../tests/simd_tests.cpp) 用 13 种宽度、4 种高度、7 种步数、7 个内核，共 2548 个比较，覆盖窄行、四种尾长、各向异性网格、奇偶缓冲、零边界和跨分块尾步。含标量自身对照。验证初始零步、临界稳定脉冲及负步数。全场最大差 0。
- [独立 Python](../tests/cli.py) 以不同的加权邻点公式检查七个 CLI，共 42 个场，最大差 5.56e−16 以内。七个 CLI 都拒绝不稳定步长。比较实现间的差值为零与离散解具有截断误差可以同时成立。
- [完整 Release](../evidence/simd/tests.log) 36/36，[关闭 SIMD、保留 MPI 与 OpenMP](../evidence/simd/portable.log) 23/23，[串行内存检查](../evidence/simd/sanitizers.log) 19/19。性能数据只取 Release。计数器实测单独运行，不要求 CTest 有硬件计数权限。

```bash
cmake -S . -B build-simd-sanitize -G Ninja -DCMAKE_BUILD_TYPE=Debug -DHEAT2D_SIMD=ON \
  -DCMAKE_CXX_FLAGS_DEBUG='-O1 -g -fno-omit-frame-pointer -Wall -Wextra -Wpedantic -Werror -fsanitize=address,undefined -fno-sanitize-recover=all'
cmake --build build-simd-sanitize -j 5
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 \
  ctest --test-dir build-simd-sanitize --no-tests=error --output-on-failure
```

## 向量化改变了什么

[构建选项](../cmake/simd.cmake) 只在实验目标上启用，保持运算次序，使用 `-fno-fast-math -ffp-contract=off`。[分派](../src/simd/dispatch.cpp) 在调用前检查 AVX2，单独编译目标文件以隔离 ISA。[指令摘录](../evidence/simd/instructions.txt) 由采集脚本检查。换 G++ 版本后若指令形状不同，应复核反汇编再解释标签。

| 名称 | 同一时间层内的行更新 | 调度 |
|---|---|---|
| scalar | 关闭 GCC 自动向量化，标量 mulsd | 逐步 |
| baseline、blocked8 | 原公式，默认 SSE2，xmm 每组两点 | 逐步、深度 8 |
| auto256、auto256_blocked8 | 同一行循环，GCC 以 -mavx2 -mprefer-vector-width=256 生成 ymm 每组四点 | 逐步、深度 8 |
| avx2、avx2_blocked8 | 手写 256 位 FP64 intrinsics，关闭额外自动向量化 | 逐步、深度 8 |

先读 [stencil 与 update_row](../include/heat2d/solver.hpp) 和 [control.cpp](../src/simd/control.cpp)，再对照 [vector_row](../src/simd/avx2.cpp)。四个相邻内点各自读旧场，写入新场的四个不同位置。五次 loadu 的起始地址允许不对齐。中心最右下标 i+3 必须 ≤ cols−2，右邻 i+4 最多取到边界 cols−1，所以循环条件为 i ≤ cols−5，余下 0～3 点用标量式。增加热源时须同步更改两套公式和独立基准。

[公共推进循环](../src/sweep.hpp) 隔离了行计算和时间调度。普通循环逐步交换双缓冲。深度 8 使用 j+k 为常数的波前，沿依赖顺序推进相邻行，最多连续处理 8 个时间层。最后不足 8 步也要按实际奇偶性选当前缓冲。该实现只覆盖串行固定零边界，未将多步波前直接用于 MPI 子域。

## 十档扫描与加长复测

性能实验中 n 表示每边**内点**数，含边界的两个 FP64 数组共 16(n+2)² B。这里仅统计推进访问的场。计时器外还保留初值和参考场，故进程内存高于图中工作集。每次从同一个非对称正弦初值出发，rx+ry=0.25。先算标量期望值，预热每种内核一次，每次恢复初值，只用 steady_clock 计推进，最后核对全场，拒绝非有限值或误差大于 1e−12。

主扫描每档步数取 8 × ceil(2²⁶ / (8n²))。每轮轮换起始内核，六种实现各五次，共 300 条。不同档位总更新量接近，跨档比较用吞吐量。下表为同档中位毫秒，完整计时和极值见[原始数据](../evidence/simd/timings.csv)与[汇总](../evidence/simd/summary.csv)。

| n | 双场 MiB | 步数 | 原版 | 自动 256 | 手写 AVX2 | 手写加分块 | 自动相对原版 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 0.018 | 65536 | 74.58 | 40.60 | 42.37 | 49.27 | 1.84× |
| 128 | 0.258 | 4096 | 79.79 | 42.25 | 44.22 | 47.70 | 1.89× |
| 240 | 0.894 | 1168 | 79.69 | 44.76 | 48.86 | 54.18 | 1.78× |
| 320 | 1.582 | 656 | 78.78 | 46.65 | 48.68 | 53.12 | 1.69× |
| 768 | 9.047 | 120 | 83.23 | 49.56 | 55.90 | 57.42 | 1.68× |
| 1024 | 16.063 | 64 | 95.15 | 60.75 | 61.85 | 61.42 | 1.57× |
| 1408 | 30.336 | 40 | 104.60 | 79.24 | 83.35 | 65.88 | 1.32× |
| 1536 | 36.094 | 32 | 112.37 | 84.02 | 88.75 | 70.69 | 1.34× |
| 2048 | 64.125 | 16 | 92.20 | 73.41 | 77.68 | 59.09 | 1.26× |
| 3072 | 144.188 | 8 | 108.82 | 90.85 | 94.27 | 66.13 | 1.20× |

![十档工作集的吞吐量和相对原版加速比](../evidence/simd/working_set.png)

主扫描五轮未覆盖所有六个顺序位置。为复核排序并检验组合收益，第二轮倒序选取三档，保留标量作全场基准，用自动加分块替换计时组中的标量，每种实现恰好在每个位置出现一次。六次中位耗时如下，另见[108 条原始值](../evidence/simd/confirm/timings.csv)和[汇总](../evidence/simd/confirm/summary.csv)。两批计时不可混用。

| n / 步数 | 原版 ms | 只分块 ms | 自动 256 ms | 手写 AVX2 ms | 手写加分块 ms | 自动加分块 ms | 组合加速比 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1024 / 192 | 288.97 | 257.61 | 172.99 | 188.07 | 184.41 | 162.35 | 1.78× |
| 2048 / 48 | 284.30 | 233.53 | 232.25 | 250.85 | 183.57 | 158.05 | 1.80× |
| 3072 / 24 | 319.75 | 260.49 | 262.48 | 274.39 | 198.96 | 176.76 | 1.81× |

3072² 上单独换自动向量化为 1.22×，在此基础上再分块为 1.48×。组合比原版少用 44.7% 的时间。六次原版落在 309.64～358.47 ms，组合为 172.59～185.03 ms。自动 256 与手写 AVX2 在这档的时间范围有重叠，不能仅凭中位数认定在其他机器上也有同样排名。小尺寸没有做自动加分块的加长计时。暂不设置自动切换阈值。

复现全部数据、独立计数和模型推导见 [Roofline 分析](roofline.md)。
