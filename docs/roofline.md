# H14 · Heat2D 单线程经验 Roofline

2026-12-24。实验问题是同一条五点差分公式改用 256 位指令后，为什么大工作集的加速比缩小。先看[十档实测和加长复测](simd.md)，再用独立校准和硬件计数检验解释。

## 从数据得到两条参照线

1. **计算量**　每个内点先算共享的 2u，再沿两个方向各做减、加、乘、累加各一次，共 1+2×4=9 FLOP。[反汇编](../evidence/simd/instructions.txt)可见每组四点用九条打包算术指令。按等价算法工作量统一计，由 P = 9n² × steps / (秒数 × 10⁹) 得到 GFLOP/s。边界、寻址和交换开销包含在时间中。
2. **计算参照 C**　[独立内核](../tools/roof_cal.cpp) 在寄存器里保留 10 条四通道 FP64 递推链，分别做乘法、加法，每轮 80 FLOP。乘数 1 对被测函数隐藏，避免乘法被消掉。用整数精确值核对全部 40 条通道，并检查[寄存器指令](../evidence/simd/cal/instructions.txt)。每次 2000 万轮，五次中位数 23.35 GFLOP/s。这是本机无 FMA、乘加均衡的实测参照。差分中加减占比更高，依赖链也不同。
3. **流式参照 B(n)**　在同一 CPU 上交替读写两个长度 (n+2)² 的数组，执行 dst[i]=src[i]+1，校验两块数组的全部结果。每遍每元素按读 8 B 和写 8 B 计算，至少遍历 2²⁷ 个元素，报告十进制 GB/s。每档一次预热、五次正式测量。每次只计循环，不计分配和检查。共[55 条校准](../evidence/simd/cal/timings.csv)，含计算参照。
4. **算术强度 I**　对单步逐行推进，假设空间复用充分，从所考察的存储层次平均读入一个旧值、写回一个新值，忽略边界，取 I = 9/16 = 0.5625 FLOP/逻辑字节。模型为 P_ref(n,I) = min(C, B(n) × I)，折点 I* = C/B(n)。带宽来自独立测量，未从求解器用时反推。

![同一逻辑 CPU 上三条经验 Roofline 与十档单步内核测量](../evidence/simd/roofline.png)

左图空心标记是手写向量内核的实测点。右图展示相同 9/16 假设下的参照与三种逐步实现。灰线仅标出 WSL 报告的 L1d 32 KiB、L2 1 MiB、L3 32 MiB 容量。横轴双场占用不等于实际驻留缓存的字节数。

| 内点数 | 流式 GB/s | 折点 FLOP/B | 参照 GFLOP/s | 自动 256 实测 GFLOP/s | 实测 / 参照 |
|---|---:|---:|---:|---:|---:|
| 32² | 108.60 | 0.215 | 23.35 | 14.88 | 63.7% |
| 128² | 57.60 | 0.405 | 23.35 | 14.29 | 61.2% |
| 768² | 44.00 | 0.531 | 23.35 | 12.85 | 55.0% |
| 1024² | 41.41 | 0.564 | 23.29 | 9.94 | 42.7% |
| 1408² | 34.53 | 0.676 | 19.42 | 9.01 | 46.4% |
| 3072² | 26.90 | 0.868 | 15.13 | 7.48 | 49.4% |

以 3072²、8 步为例，自动向量化耗时 90.85 ms，9×3072²×8 / 0.090853 ≈ 7.48×10⁹ FLOP/s。9/16 低于 0.868，模型取带宽斜线。小网格 32² 的折点仅 0.215，模型取计算平台。1024² 靠近交点，微小波动即可改变分类，不宜据此硬编码切换阈值。

**解释范围**　五个邻点载入会产生多条 load 指令。空间复用、写分配、预取、跨行重复读取、缓存层次和边界都会改变实际传输量。上表只比较逻辑字节，49.4% 不能读成 DRAM 利用率。时间分块可以跨时间层复用，故 [CSV](../evidence/simd/summary.csv) 中分块行的模型值及比例留空。不能把深度 8 当作流量恰好降到 1/8。

## 硬件计数给出的额外证据

[原始计数](../evidence/simd/counters/events.csv)与[按更新点归一化的中位数](../evidence/simd/counters/summary.csv)来自单独进程。Linux perf_event_open 以一组事件只计当前线程的用户态推进。每档五个版本各五次、轮换位置，共 75 次，全部与标量参考的全场差为 0，enabled_ns 与 running_ns 相等且大于零。规模与步数沿用十档主扫描。表内每格为指令数 / 周期数，按每个内点每步计。

| n | 原版 | 自动 256 | 手写 AVX2 | 自动加分块 |
|---|---:|---:|---:|---:|
| 128 | 9.72 / 2.37 | 4.28 / 1.23 | 4.50 / 1.31 | 4.74 / 1.22 |
| 1024 | 9.53 / 2.67 | 4.03 / 1.63 | 4.28 / 1.78 | 4.31 / 1.57 |
| 3072 | 9.51 / 2.79 | 4.01 / 2.33 | 4.26 / 2.34 | 4.27 / 1.49 |

两端的 SIMD 指令数收益相近，周期数收益却相差明显。在 3072² 上加时间分块使每点指令增加约 6%，周期减少约 36%，通用 cache_misses 事件由每点 0.01967 降到 0.00244。这与复用改善、数据移动压力减轻相符。通用事件的映射受硬件和虚拟化影响，不能直接换算某一级命中率或内存控制器字节数。WSL 绑核只限定虚拟 CPU，未锁频或隔离宿主负载，仍有测量波动。若要断言物理带宽饱和，需在支持内存控制器读写计数的平台上复核。

## 独立复现

先按 [SIMD 手册](simd.md) 构建、通过正确性检查。以下使用 Linux 的 Python 3，绘图另需 NumPy、Matplotlib，本机科学计算环境位于 ~/.venvs/science。采集使用空的新目录，建议关掉重负载任务。若允许 CPU 列表不含 0，把 cpu 换成可用的同一个逻辑 CPU。

```bash
set -e
taskset -pc $$
cpu=0
out=build-simd/run-$(date +%Y%m%d-%H%M%S)
python3 -B scripts/simd_run.py build-simd "$out" --cpu "$cpu"
python3 -B scripts/confirm_simd.py build-simd "$out/confirm" --cpu "$cpu"
python3 -B scripts/roof_calibrate.py build-simd "$out/cal" --cpu "$cpu"
python3 -B scripts/roof_report.py "$out"
~/.venvs/science/bin/python -B scripts/roof_plot.py "$out"
# 可选，依赖 Linux 计数权限和 HEAT2D_COUNTERS=ON
python3 -B scripts/simd_counters.py "$out/counters" --build build-simd --cpu "$cpu"
```

已有数据可离线复算，下面的命令不会改写原件，也无需计数权限。

```bash
mkdir -p build-simd
tmp=$(mktemp -d build-simd/check.XXXXXX)
cp -r evidence/simd/. "$tmp/"
python3 -B scripts/roof_report.py "$tmp"
python3 -B scripts/simd_counters.py "$tmp/counters"
for file in summary.csv confirm/summary.csv counters/summary.csv; do
    cmp "evidence/simd/$file" "$tmp/$file" || exit 1
done
~/.venvs/science/bin/python -B scripts/roof_plot.py "$tmp"
```

[数据审查](../scripts/roof_report.py) 核对编译器、CPU、顺序、步数、重复次数、校准工作量与误差。[反例测试](../tests/roof_records.py) 涵盖缺行、重复、NaN、超差、校准速率错误和计数调度不完整。每批 environment.txt 记录版本、目标编译行、二进制摘要与绑定信息。原始采集依次使用 5671cb7、6be9c4d、9bfc69d 和 e2e5f04。各轮之间扩充候选或增加工具，首次扫描的六种实现和调度保持不变。

**开源对读**　根据项目已有记录，可对照 [BabelStream v5.0 的 OpenMP Triad](https://github.com/UoB-HPC/BabelStream/blob/v5.0/src/omp/OMPStream.cpp#L170-L187) 练习按数组读写核算逻辑字节。Triad 涉及三个数组，本轮自写的双数组流使占用匹配温度场。仅在需要跨平台比较时再按[上游许可](https://github.com/UoB-HPC/BabelStream/blob/v5.0/LICENSE)复现。

2026-12-26 复核时原 ERT GitHub 候选路径返回 404。根据 [ORNL 的项目清单](https://github.com/ORNL/HeCBench/blob/master/README.md#L772) 更新为 [Berkeley Lab 上游](https://bitbucket.org/berkeleylab/cs-roofline-toolkit/)。已阅读[第三方 ERT 1.1.0 镜像的 driver1](https://github.com/uo-cdux/ert-mirror/blob/09663aad764d3c6cefa4d9de1f1213b5f03af9df/Empirical_Roofline_Tool-1.1.0/Drivers/driver1.cxx#L326-L485)，可对照工作集扫描和屏障安排。上游访问、许可证与本机兼容性待核验，未复制、运行或引用其性能数字。
