# H15～H16 · OpenMP 与 SIMD 联合实验

2026-12-26，在 WSL2 Ubuntu 24.04、Ryzen 9 8945HX、G++ 13.3、Windows 平衡电源模式下实测。研究同一五点差分在固定问题规模下如何随线程数扩展，分别考察向量宽度、线程同步、绑核与数据移动。结论只覆盖这台机器的单进程 OpenMP。

## 四条代码路径

| CSV 标签 | heat2d_omp 参数 | 行内计算 | 每步的缓冲切换 |
|---|---|---|---|
| omp | 无 | 默认宽度，实测 xmm | single 交换共享数组 |
| local | --local | 默认宽度，实测 xmm | 线程各自交换私有指针 |
| simd | --simd | omp simd，实测 ymm | single 交换共享数组 |
| simd_local | --simd-local | omp simd，实测 ymm | 线程各自交换私有指针 |

[内核选择](../src/openmp.cpp) 在进入时间循环前检查 AVX2。[CMake](../cmake/simd.cmake) 只对宽向量内核和流式校准等专用对象启用 AVX2。求解保持 FP64、-O3、-fno-fast-math、-ffp-contract=off。普通 OpenMP 构建无需新 ISA，未更改默认入口。[反汇编](../evidence/omp-scale/instructions.txt) 显示两个默认内核已有 128 位向量指令，两个新内核用 256 位指令。这里测试的是编译选项与 omp simd 的组合。

[外层调度](../src/omp_sweep.hpp) 用 omp for schedule(static) 连续分行。第一版把行更新作为运行期函数指针传入，每行多一次间接调用。改用 C++17 的 template&lt;auto row&gt; 固定目标，复查 Release 目标文件后间接调用消失。[内层循环](../src/simd/openmp.cpp) 直接复用 [stencil](../include/heat2d/solver.hpp)。同一行四个相邻内点可并发读取同一个旧场，写入不同新位置，编译器处理不足四点的尾部。

**同步为何安全**　每步 omp for 结尾的隐式屏障保证所有行都完成。共享版本由 single 执行一次交换，随后再同步。私有版本各线程只交换自身的指针值，仍共享两块场内存，离开并行区后只在奇数步调整 Field 的当前缓冲。删掉第一个屏障可能让下一个时间层读到还未更新的相邻行。改变边界条件时应重新审查依赖。串行时间分块使用跨层波前，本次 OpenMP 内核逐层推进。

## 构建、验证与调试

从项目根目录在 Linux Bash 运行。要求 G++、CMake ≥3.22、Ninja、OpenMP、AVX2、Python 3，完整回归另需 MPI。性能采集还需要 objdump，画图需要 NumPy 和 Matplotlib。

```bash
set -eo pipefail
cmake -S . -B build-scale -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=ON -DHEAT2D_MPI=ON \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror'
cmake --build build-scale -j 6
ctest --test-dir build-scale --no-tests=error --output-on-failure
OMP_NUM_THREADS=4 OMP_DYNAMIC=false build-scale/heat2d_omp --simd-local sine 12 11 0.001
for p in 1 2 4 8 16 32; do
  for v in --simd --simd-local; do
    OMP_DYNAMIC=false OMP_NUM_THREADS=$p OMP_WAIT_POLICY=PASSIVE \
      build-scale/heat2d_omp "$v" verify > build-scale/verify.csv
    cmp evidence/convergence.csv build-scale/verify.csv
  done
done
```

[双场回归](../tests/omp_simd_tests.cpp) 对照关闭向量化的标量内核。每档 4 种实现 × 7 种宽度 × 3 种高度 × 4 种步数，共 336 组。六档合计 2016 组，两块缓冲的最大差均为 0。覆盖少于线程数的行数、非整除行数、窄行、尾长、奇偶交换、负步拒绝与零边界。另有[独立 Python 公式](../tests/cli.py)的 12 个场，最大差 5.56e−16 以内，两条新路径都拒绝了不稳定步长。

[实测日志](../evidence/omp-scale/numeric.log)中 12 份四档误差表与[原表](../evidence/convergence.csv)逐字节相同。正弦解 t=1/64，N=128 最大误差约 5.69e−6，末阶 2.00016。异机先看 1e−12 的场对照容差、离散模态误差和 [1.9,2.1] 的收敛阶要求。要定位分歧可用 Debug 版以 1、2、4 线程逐次运行 omp_simd_tests，分别检查 current、next 与边界。

## 计时协议

1. [采集脚本](../scripts/omp_scale_run.py) 读取 Linux 线程同胞组，本机 16 个可见核心，各两个逻辑 CPU。主组 spread 按可见核心编号的四位反转顺序，先取 CPU 0、16、8、24、4、20、12、28 等，每核先选一个逻辑 CPU，32 线程再使用同胞。对照组 close 在 4、8 线程取连续核心的第一个逻辑 CPU。两种标签均表示显式列表的生成规则，libgomp 都设置 OMP_PROC_BIND=close、OMP_PLACES 为有序单 CPU 列表、OMP_DYNAMIC=false、GOMP_SPINCOUNT=300000。运行前后核对每个线程的单 CPU 掩码与顺序，逐次核对真实线程数。WSL 只暴露一个 L3 组，不能从这些编号推断宿主芯粒位置。
2. [计时程序](../tools/omp_scale.cpp) 先以同一非对称非零场运行标量参考，rx+ry=0.25。预热每个候选一次，恢复相同初值，轮换顺序各测 5 次。并行组的五种实现各占每个出场位置一次，两个串行对照轮流先运行。steady_clock 只包围推进或独立流式循环，包含并行区和同步，排除重置、核对及 I/O。每次计时后核对结果。记录有 [环境与编译行](../evidence/omp-scale/environment.txt)、[CPU 分组](../evidence/omp-scale/siblings.json)和[原始秒数](../evidence/omp-scale/timings.csv)。
3. n 为每轴内点数。双场工作集按 16(n+2)² B 计，三档约 16.06、64.13、144.19 MiB。每档的所有求解器用相同步数。S = 当批串行 auto256_blocked8 中位耗时 / 当前内核中位耗时，E = S/p。GLUP/s = n² × steps / (秒数 × 10⁹)。另给出同线程原 OpenMP 的耗时比 vs_omp 和同一实现单线程的耗时比 vs_own_one。两批数据独立计算。串行基线在实验前选定，另保留未分块 auto256 便于比较。
4. [独立流式循环](../tools/omp_stream.cpp) 在同样大小的两个数组间执行 dst[i]=src[i]+1，交换私有指针，每步一处工作共享屏障，计时后逐元素精确核对两块数组。B = 16(n+2)² × steps / (秒数 × 10⁹) GB/s。这里按一次逻辑读写计，包含缓存复用与同步，未计写分配等额外物理传输。求解器和流式循环的读模式不同，不能据此断言 DRAM 峰值或换算饱和百分比。

## 主测与加长复测

主测含 30 次串行、480 次 OpenMP 求解和 120 次独立流。第二批步数翻倍，反转 8、16、32 线程的测量顺序，另含 30 次串行、180 次 OpenMP 求解和 45 次流。两次使用同一可执行文件，摘要见[复测环境](../evidence/omp-scale/confirm/environment.txt)。所有 720 次求解均与禁用向量化的标量场逐点相同，165 次流校准均精确匹配。

![三档工作集的强扩展与独立双数组流](../evidence/omp-scale/scaling.png)

下表固定为 simd_local 与 spread，时间单位为 ms。每行的加速比和效率取该行三个线程数中中位时间最短的一组，不在不同内核之间挑选。主测有[四种实现与极值](../evidence/omp-scale/summary.csv)、[串行及带宽](../evidence/omp-scale/controls.csv)。加长复测有[原始值](../evidence/omp-scale/confirm/timings.csv)、[汇总](../evidence/omp-scale/confirm/summary.csv)及[对照](../evidence/omp-scale/confirm/controls.csv)。

| 内点 / 步数 | 优化串行 | 8 线程 | 16 线程 | 32 线程 | 最快线程数 | S | E |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1024² / 192 | 162.68 | 27.36 | 21.75 | 32.73 | 16 | 7.48× | 46.7% |
| 1024² / 384 | 341.00 | 56.16 | 50.53 | 61.71 | 16 | 6.75× | 42.2% |
| 2048² / 48 | 154.89 | 69.35 | 34.53 | 27.36 | 32 | 5.66× | 17.7% |
| 2048² / 96 | 369.44 | 136.44 | 73.75 | 51.91 | 32 | 7.12× | 22.2% |
| 3072² / 24 | 189.10 | 99.76 | 98.81 | 97.99 | 32 | 1.93× | 6.0% |
| 3072² / 48 | 372.86 | 205.10 | 187.87 | 188.44 | 16 | 1.98× | 12.4% |

### 怎样解释这些数

- **把 SIMD 收益单独算出来。** 固定 1024²、192 步、16 线程，保留共享交换时，从 omp 的 39.72 ms 到 simd 的 23.68 ms，约 1.68×。再改成私有交换到 21.75 ms，另有约 1.09×。合计相对同线程原 OpenMP 为 1.83×。7.48× 的分子则是优化串行的 162.68 ms。1024²、8 线程主测中 simd 比 simd_local 快，私有交换不保证总有收益。
- **单线程开销。** 主测 1024²、2048²、3072² 的串行 auto256 分别为 178.09、222.79、267.72 ms。相同逐层推进的单线程 simd 为 176.75、240.30、281.92 ms，相对变化约 −0.8%、+7.9%、+5.3%。这里还含行循环代码生成与运行噪声，不能把全部差值归为 OpenMP 启动成本。单线程没有叠加串行时间分块。
- **绑核与重复波动。** 1024²、4 线程主测的 simd_local 从连续排布的 55.13 ms 降至分散排布的 46.44 ms，2048² 同为 4 线程时连续排布反而更快，分别为 84.11 和 90.03 ms。2048² 的 32 线程主测为 25.96～31.23 ms，加长测为 43.62～77.10 ms，两批串行基线也有变化。32 线程的中位排名在两批都靠前，耗时波动较大。此档流带宽从 8 到 16 线程出现跃升，可进一步改变网格宽度检验缓存容量敏感性。
- **3072² 的平台区。** 主测 4、8、16、32 线程流带宽为 35.14、34.71、37.34、38.16 GB/s。加长测的 8、16、32 线程分别为 35.32、39.77、40.18 GB/s。求解器同时趋平。加长测 16 与 32 线程的耗时范围分别为 181.75～191.21 和 184.99～196.27 ms，排名反转且范围重叠。数据移动与同步是优先排查对象。若只追求本机低延迟可先试 16 线程，需要兼顾并发任务时优先试 8 线程。未测宿主 DRAM 实际流量，未锁频，未隔离 Windows 调度。保留默认路径，不按网格硬编码线程数。

## 复现实验与审查记录

完整协议依赖可见的 16 核、每核两个逻辑线程。较小机器可直接在可用线程数下运行求解和离线统计。使用空输出目录，采集时保持电源模式不变，停止其他计算密集任务。下方 power 参数用于记录宿主状态，运行前在 Windows 用 powercfg.exe /GETACTIVESCHEME 查实后替换。它不会切换模式。

```bash
set -eo pipefail
out=build-scale/run-$(date +%Y%m%d-%H%M%S)
power='Windows Balanced'
python3 -B scripts/omp_scale_run.py build-scale "$out" --power "$power"
python3 -B scripts/omp_scale_report.py "$out"
~/.venvs/science/bin/python -B scripts/omp_scale_plot.py "$out"
python3 -B scripts/omp_scale_run.py build-scale "$out/confirm" --power "$power" --confirm
python3 -B scripts/omp_scale_report.py "$out/confirm" --confirm
```

只从已有原始记录重建结果时，在项目根目录执行以下命令。报告脚本验证测量范围、重复编号、轮换位置、实际线程与 CPU 序列、时间有限性和场误差。[测试](../tests/omp_scale_records.py)还会故意破坏临时 CSV，确认缺测、重复、错绑核和超差不会被接受。

```bash
set -eo pipefail
mkdir -p build-scale
tmp=$(mktemp -d build-scale/offline.XXXXXX)
cp -r evidence/omp-scale/. "$tmp/"
python3 -B scripts/omp_scale_report.py "$tmp"
python3 -B scripts/omp_scale_report.py "$tmp/confirm" --confirm
for f in summary.csv controls.csv confirm/summary.csv confirm/controls.csv; do
    cmp "evidence/omp-scale/$f" "$tmp/$f"
done
~/.venvs/science/bin/python -B scripts/omp_scale_plot.py "$tmp"
```

**开源对读**　[BabelStream v5.0 的 CPU Copy/Mul](https://github.com/UoB-HPC/BabelStream/blob/v5.0/src/omp/OMPStream.cpp#L101-L139) 适合核对一读一写的逻辑字节。[Triad](https://github.com/UoB-HPC/BabelStream/blob/v5.0/src/omp/OMPStream.cpp#L170-L187) 多读一个数组。先复算本项目两块缓冲的字节数，需要跨平台基准时再按[上游许可](https://github.com/UoB-HPC/BabelStream/blob/v5.0/LICENSE)复现。本次只读相关源码，实验独立实现，未复制或运行上游。

### 回归证据

[Release 46/46](../evidence/omp-scale/release.log)、[关闭 SIMD 23/23](../evidence/omp-scale/portable.log)、[OpenMP 与 SIMD 的 ASan、UBSan 检查 39/39](../evidence/omp-scale/sanitizers.log)。检查器构建关闭 MPI，功能验证不使用其计时。ASan 与 UBSan 不检测全部数据竞争。

```bash
cmake -S . -B build-scale-san -G Ninja -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=ON \
  -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_FLAGS_DEBUG='-O1 -g -fno-omit-frame-pointer -Wall -Wextra -Wpedantic -Werror -fsanitize=address,undefined -fno-sanitize-recover=all'
cmake --build build-scale-san -j 5
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 \
  ctest --test-dir build-scale-san --no-tests=error --output-on-failure
```
