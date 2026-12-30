# 独立带宽参照 · Triad

同一台机器上，三个连续数组在不同线程数下能达到多高的逻辑带宽？将曲线与热方程的吞吐量并排检查，用于筛选瓶颈假设。此程序独立于求解器，需 C++17、OpenMP 和 Release 构建。

## 运行

```bash
cmake -S . -B build-release -G Ninja -DCMAKE_BUILD_TYPE=Release -DHEAT2D_OPENMP=ON
cmake --build build-release --target heat2d_triad
OMP_DYNAMIC=false OMP_NUM_THREADS=2 ./build-release/heat2d_triad 10003 5 2
```

参数依次为每个数组的元素数 N、每次计时的遍数 PASSES 和正式重复数 REPEATS，均为正整数。示例只检查功能，应输出两条数据，threads 为 2，max_abs_diff 为 0。正式对照使用与求解器相同的绑定和电源模式，取超过末级缓存的规模。若取 N=16777216，三个双精度数组共 384 MiB。正式采样至少五次，报告中位数和范围。小数组可能主要测到缓存和同步。

## 数据流与口径

- 读 [src/triad.cpp](../src/triad.cpp)。每次重置三个数组，一次完整预热后才记录正式数据。计时包含一次并行区启动与退出、各遍运算及同步，排除重置、校验与输出。threads 取自实际计时并行区。
- 每遍计算 `dest[i] = src[i] + 0.5 * c[i]`，由静态调度分工。各线程在隐式屏障后交换私有指针，使下一遍读取上一遍结果。奇数遍最终读 a，偶数遍读 b。整数初值与半整数增量可精确表示，计时外按闭式结果逐元素严格比较。仅在所有元素匹配时输出 0，失败立即非零退出。
- 每元素读两个 double、写一个 double，逻辑带宽为 `24 × N × PASSES / seconds / 10⁹` GB/s。先复算单条 CSV 检查单位，再按线程数汇总。普通写入可能触发写分配与额外读流量，缓存也可能复用数据。此值不能当作实测 DRAM 流量或硬件峰值。五点差分有行复用，不能把五次读取简单等同五次内存传输。
- 两条曲线若在相近线程数趋平，带宽限制值得进一步验证。若走势分离，继续检查调度、同步和工作集。只凭此对照无法认定具体硬件瓶颈。

已阅读 [BabelStream v5.0 的 OpenMP Triad](https://github.com/UoB-HPC/BabelStream/blob/v5.0/src/omp/OMPStream.cpp#L158-L184) 和[许可](https://github.com/UoB-HPC/BabelStream/blob/v5.0/LICENSE)。本地独立实现，未复制或执行上游代码。数据仅标为 Heat2D Triad 参照结果。
