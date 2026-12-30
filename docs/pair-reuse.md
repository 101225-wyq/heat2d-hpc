# 两步分块能否让相邻时间层复用缓存

**单线程内区对照 · 2026-12-26**　在 2048×256 个内点上，时间分块深度从 1 增到 2 后，每千次内点更新的 Linux `cache-misses` 事件中位数由 16.029 降到 8.992，约减少 44%。同批每点周期中位数却由 2.527 升至 2.651。单看这个缓存事件无法预言整次求解耗时。

## 怎样隔离行访问顺序的影响

用 [pair_reuse.cpp](../tools/pair_reuse.cpp) 固定一个矩形，取 2048² 内点在 4 进程、每进程 2 线程均分时的 256 行。两层数组各为 2050×258 个 double。边界固定为零，初值由行列编号产生，扩散数 rₓ = rᵧ = 0.2。每次推进 16 步，合计 8,388,608 次内点更新（LUP）。每个进程只运行一个深度，绑在 WSL 逻辑 CPU 0。

四组都用 [advance_blocked](../src/blocked.cpp) 调用 [wavefront](../src/sweep.hpp) 和同一个 [update_row](../include/heat2d/solver.hpp)。深度 1 按时间层逐行扫完整场。深度 2 在生成中间层第 j 行后就用到它，继续更新下一时间层的第 j−1 行，复现 V3.2 内区主要的读写顺序。深度 4、8 进一步沿时间维推进。这里没有进程间通信、线程分区接缝、探测或等待。多步深度仅用于观察复用趋势。

核验在计数窗口外进行。以相同初始场执行普通串行 `advance`，`max_difference` 分别比较第 16 步与第 15 步的全场，包含边界，并拒绝非有限值。32 次硬件采样和 4 次模拟均为双层最大绝对差 0。

## 实测与模拟

| 深度 | 周期 / LUP | 指令 / LUP | 硬件 refs / 千 LUP | 硬件 misses / 千 LUP | 模拟 D1 未命中 / 千 LUP | 模拟 LL 未命中 / 千 LUP |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2.527 | 9.541 | 1133.792 | 16.029 | 501.964 | 251.228 |
| 2 | 2.651 | 9.532 | 833.816 | 8.992 | 502.443 | 126.101 |
| 4 | 2.513 | 9.528 | 685.503 | 4.890 | 502.564 | 63.051 |
| 8 | 2.417 | 9.526 | 615.373 | 3.088 | 502.504 | 31.526 |

- [PMU 原始记录](../evidence/hybrid-tail/reuse/pmu.csv)为 8 轮交错采集，每轮四种深度各一次，后四轮倒序轮换。各列分别取中位数。使用 [TeamCounters](../tools/team_counters.hpp) 调用 `perf_event_open`，进程启动、初始化与核验均在窗口外。用户态计数含窗口边缘极少量控制开销。4 个事件成组读取，要求 enabled 和 running 时长相等。WSL 的 [sysfs 事件编码](../evidence/hybrid-tail/reuse/environment.txt) 已归档。保留 Linux 通用事件名，不把它们指定为某一级缓存的缺失率或 DRAM 字节数。
- [Cachegrind 记录](../evidence/hybrid-tail/reuse/cachegrind.csv)每个深度运行一次。用 `--instr-at-start=no` 和代码中的 START/STOP 只模拟推进区间。D1、I1 都设 32 KiB，LL 设 1 MiB，均为 8 路、64 B 行。LL 在此模拟一个近似私有二级缓存容量的统一缓存。数据读加写的未命中分别为 `D1mr + D1mw` 和 `DLmr + DLmw`，不计指令未命中。模型不含真实的共享缓存、线程竞争和硬件预取，不能将 LL 列直接与 PMU misses 做数值比对。
- 一条含边界的温度行有 16,400 B，五点格式跨三行，三行合计已超过 32 KiB。D1 模拟未命中几乎不变，更大的模型缓存能保留相邻步所需的多行数据。深度 2 的 LL 未命中约为逐层扫描的一半。进一步加深能继续降低未命中，但实际并行会增加对边界数据的要求。四组周期范围重叠，不能据此单独决定上线深度。

## 复现

在项目根目录先回放。仅需要 Python 3.10 或更高版本和存档文件。脚本会检查轮次顺序、事件计数、计数器运行时长与双层误差。

```bash
python3 -B scripts/pair_reuse.py report evidence/hybrid-tail/reuse
```

重新采集使用 Linux、taskset、G++、OpenMP、Valgrind 3.22 和对应 cachegrind.h。WSL 需允许用户态硬件事件，CPU 0 应在可用集合内。新目录不能已存在。每次先结束其他计时和编译任务。

```bash
mkdir -p build-hybrid/reuse
trial=$(mktemp -d build-hybrid/reuse/trial.XXXXXX)
taskset -c 0 python3 -B scripts/pair_reuse.py collect "$trial/data"
python3 -B scripts/pair_reuse.py report "$trial/data"
```

[采集脚本](../scripts/pair_reuse.py)把可执行文件和 Cachegrind 全量输出留在 build-hybrid/reuse 内，数据表写入指定的新目录。若硬件事件不可用，采集命令会报错，已有存档仍可离线回放。模拟数据会受地址布局和编译器影响，重采时优先核验循环次序、双层场及数量级。
