# 在计算中调用 MPI_Test，能减少多少通信等待？

**H67～H68 · 2026-12-27 · 实现 cc4eae7**　固定 4 个 MPI 进程、每进程 2 个 OpenMP 线程。在[非阻塞重叠版](mixed-overlap.md)中插入分段检查。主对照是同一批作业中没有轮询的 `overlap`，另测默认的 `blocking`。下文的 K 表示进程主线程每计算多少条独立行检查一次。

> **H69 勘误**　这里的数字来自原始实现 cc4eae7。后续发现首末进程的两个发送槽与邻居方向对应错误，会检测一个空邻居并漏查一个真实发送。最终 Waitall 仍完成所有请求，温度与热量检查有效。旧版 done_pct 包含空邻居，不能解释为真实完成比例，文中对检测范围的描述是设计意图。保留历史计时作为原实现的记录。请用[修正后同批实测](mixed-light.md)比较轮询策略。

## 结果和取舍

**大网格 DRNR 可以试用 K=1，小网格继续保留原选项。** 96 个独立 MPI 作业共 1440 次常规运行和 1440 次诊断运行，两层与串行的最大差均为 0。大网格两次验证都缩短了 DRNR 的推进中位数与 P90，计入轮询的 MPI 用时仅在首轮明显下降。小网格 K=16 相对阻塞基线的 P90 在两个布局和两次验证中都下降，相对未轮询重叠版则各有一次反向变化。默认仍为 `blocking`，未按网格大小自动切换。

![两次独立验证相对同批 overlap 的变化](../evidence/mixed-progress/confirm.png)

### 常规运行和独立诊断

下表时间单位为 ms。前三个时间列为推进中位数 / P90，MPI 列为诊断中 MPI 调用累计用时的中位数。胜次按同作业内轮询版比重叠版推进更快计，统计基线随批次重测。

| 验证 | 每轴区间 | 边界 | K | 阻塞 | 重叠 | 轮询 | MPI 重叠 → 轮询 | 胜次 |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| 首轮 | 256 | DRNR | 16 | 2.190 / 3.251 | 2.215 / 2.922 | 2.064 / 3.054 | 0.752 → 1.003 | 22/36 |
| 首轮 | 256 | RNDR | 16 | 1.923 / 3.273 | 1.887 / 3.149 | 1.738 / 3.010 | 0.866 → 0.860 | 20/36 |
| 首轮 | 1024 | DRNR | 1 | 25.495 / 38.969 | 23.964 / 36.984 | 22.949 / 36.600 | 6.975 → 5.772 | 22/36 |
| 首轮 | 1024 | RNDR | 1 | 25.104 / 39.332 | 24.516 / 37.372 | 27.271 / 37.616 | 6.745 → 7.425 | 16/36 |
| 均衡 | 256 | DRNR | 16 | 2.058 / 3.520 | 2.026 / 3.531 | 2.029 / 2.921 | 0.864 → 1.040 | 23/36 |
| 均衡 | 256 | RNDR | 16 | 2.006 / 3.019 | 1.792 / 2.560 | 1.822 / 2.751 | 0.806 → 0.768 | 18/36 |
| 均衡 | 1024 | DRNR | 1 | 24.601 / 37.724 | 23.484 / 36.828 | 22.773 / 33.670 | 6.326 → 6.358 | 20/36 |
| 均衡 | 1024 | RNDR | 1 | 25.215 / 39.874 | 23.637 / 34.650 | 23.612 / 34.857 | 6.729 → 5.948 | 24/36 |

### 时间花到哪里去了？

以下为位置均衡复测的诊断中位数。`Waitall`、整轮检测和非主线程 Halo 屏障时间均以 ms 计。完成比例指在最终等待前被检测为完成的真实请求占比。

| 区间和布局 | Waitall 重叠 → 轮询 | 检测用时 | 检测次数 | 完成比例 | Halo 屏障重叠 → 轮询 |
|---|---:|---:|---:|---:|---:|
| 256 DRNR | 0.757 → 0.877 | 0.128 | 1,219.5 | 77.00% | 0.847 → 0.875 |
| 256 RNDR | 0.726 → 0.650 | 0.110 | 1,230.5 | 77.30% | 0.848 → 0.672 |
| 1024 DRNR | 5.849 → 4.059 | 2.046 | 41,672 | 89.54% | 6.374 → 6.194 |
| 1024 RNDR | 6.302 → 3.865 | 2.016 | 39,772.5 | 89.58% | 6.716 → 6.411 |

- **1024 DRNR**　K=1 的推进中位数在首轮和均衡复测中分别缩短 4.23% 和 3.03%，P90 缩短 1.04% 和 8.57%。首轮 `Waitall` 从 6.521 降至 3.942 ms，检测用时 2.037 ms，合计 MPI 用时下降 17.24%。均衡复测中 `Waitall` 仍缩短约 30.6%，但检测用时已与节省的等待相当，MPI 合计反而上升 0.50%。最终等待缩短了，但仅凭这一项无法推断整个通信成本下降。与同批阻塞基线相比，均衡复测的中位数、P90 和 MPI 用时分别下降 7.43%、10.75% 和 20.69%。
- **1024 RNDR**　把同一间隔用于旋转布局，首轮推进中位数上升 11.23%，均衡复测下降 0.11%。P90 两轮分别上升 0.65% 和 0.60%。两种布局通信行长、请求数相同，完成比例接近，仍需分别比较端到端表现。
- **256 DRNR 和 RNDR**　轮询相对重叠版的 P90，DRNR 两轮分别变化 +4.52% 和 −17.28%，RNDR 分别为 −4.40% 和 +7.47%。对比同批阻塞版，DRNR 分别降低 6.04% 和 17.02%，RNDR 分别降低 8.03% 和 8.86%。因此应明确区分两条基线。DRNR 的轮询虽检测到大量已完成请求，最终等待仍较长，MPI 总耗时分别上升 33.51% 和 20.46%。小网格独立行少，检测开销、进程到达时间与线程同步都值得继续分离测量。
- **稳定性**　[首轮逐批剔除](../evidence/mixed-progress/confirm/robustness.csv)和[均衡复测逐批剔除](../evidence/mixed-progress/repeat/robustness.csv)显示，均衡复测的 1024 DRNR 去掉任意一批后，推进中位数变化在 −3.2% 到 −1.6%，P90 在 −9.5% 到 −7.2%，MPI 用时在 −4.2% 到 +7.7%。该组常规胜次为 20/36，仍有 16 个区组没有跑赢。结论限于本机单节点和这组工作量。

下一步可固定行划分与请求顺序，对比只检查接收请求、每步限定轮询次数和一次 `MPI_Testsome` 扫描多个请求。沿用同批未轮询基线、独立验证及两层和热量验收，避免单凭 `Waitall` 的变化选择策略。

## 实现和进展机制

[混合求解器接口](../include/heat2d/mixed_hybrid.hpp)增加 `MixedExchange::poll` 和末尾整数参数 `poll_rows`。只有轮询模式接受正整数 K，其他模式用默认值 0。进程间在[参数核对](../src/mixed_mpi.cpp)时比较通信模式和 K，拒绝不一致或非法参数时保留两层温度。单进程走无邻居路径。

1. [投递阶段](../src/mpi_halo.hpp)由初始化 MPI 的主线程在旧层先收后发，两次 `MPI_Irecv`、两次 `MPI_Isend`，整行含两侧壁。物理端对应的 `MPI_PROC_NULL` 不参与轮询。其他线程仅作本地计算，符合 `MPI_THREAD_FUNNELED`。
2. [poll_work](../src/mixed_hybrid.cpp) 在主线程每完成 K 条独立行后，若还有独立行，只对仍活动的真实邻居请求各调用一次 `MPI_Test`。返回完成的请求从检查列表移除。所有请求都已完成时，剩余独立行连续计算。`end-first > interval` 避免最后一段与 `Waitall` 紧挨着重复检查，也避免 `first+INT_MAX` 溢出。
3. 最后统一调用 `MPI_Waitall`。已完成的非持久请求槽可为空。线程完成 Halo 屏障后才读接收区，补算邻接进程切口的行，在步末屏障后交换指针。只有一行的分区可能从两个方向收数据，这行只更新一次。没有独立行时不会检测。
4. 固定每轴 256 个区间时，4 个主线程的独立行数分别为 33、31、31、31。K=16 时每步至多有 2、1、1、1 个检查点。K=64 时记录到的检测次数必须为零。1024 个区间时对应 129、127、127、127 行。主线程之外的工作线程不分段，也不读写请求。

本机 Open MPI 4.1.6 的 `ompi_info` 显示 `OMPI progress: no`，安装头文件中 `OPAL_ENABLE_PROGRESS_THREADS=0`。按这个版本的[默认请求检查路径](https://github.com/open-mpi/ompi/blob/v4.1.6/ompi/request/req_test.c#L31-L95)，已完成的请求可以直接返回，初次检查尚未完成时会调用一次 `opal_progress()` 再复查。[进展函数](https://github.com/open-mpi/ompi/blob/v4.1.6/opal/runtime/opal_progress.c#L223-L248)运行注册的回调。这给了 MPI 在应用计算期间处理事件的机会。一次检查可能观察到早就完成的请求，其他调用也可能推动该请求。检测次数和成功率不能单独证明实际通信进展或后台并行程度。上游源码仅用于对照，未复制或自行构建上游库。


## 如何实测

[运行顺序和筛选规则](../scripts/mixed_progress_run.py) · [计时程序](../tools/mixed_hybrid_bench.cpp) · [统计复算](../scripts/mixed_progress_report.py) · [顺序和异常数据回归](../tests/mixed_progress_records.py)

### 统一条件

- [实验环境](../evidence/mixed-progress/scan/environment.txt) 为 AMD Ryzen 9 8945HX，WSL2 Ubuntu 24.04，G++ 13.3，Open MPI 4.1.6，C++17 Release，`-O3 -DNDEBUG -ffp-contract=off`，关闭项目 SIMD。4×2 固定 CPU 0、2、4、6、8、10、12、14，分别来自 WSL 拓扑的 8 个不同核心。`OMP_DYNAMIC=FALSE`，`OMP_WAIT_POLICY=ACTIVE`。前后检查绑核，每次启动前观察 0.4 s，要求均值忙占比 ≤5%、单核峰值 ≤25%。每次超过门槛会重新检查，最多 30 次，未删除已完成的慢轮。
- [物理设置](../tools/mixed_cases.hpp) 为单位正方形，$\alpha=k=1$，$T_0=20+40\sin(\pi x)\sin(\pi y)$。N 是每轴区间数，网格有 $(N+1)^2$ 个物理节点。$\Delta t=1/(8N^2)$，96 步，同规模终止时间一致。边界顺序是左、右、下、上。DRNR 为左壁恒温 20，右壁对流系数 2、环境温度 0，下壁外法向温度梯度 4，上壁对流系数 2、环境温度 10。RNDR 逆时针旋转 90°，参数随壁面一起转。
- 每个区组是一个独立 MPI 作业，跑 2 个规模 × 2 种布局，同例的模式连续执行。每次先预热 8 步，常规计时与诊断分别重置双层，各跑 96 步，先后顺序平衡。每次对照串行第 96 和 95 步。常规版编译掉逐步读钟和诊断计数，取最慢 rank 的推进时间，含参数检查、投影、建队、计算、通信、同步和退出，排除 MPI 启动、分发回收、串行参照与核验。另保留 `total_ms`，范围从分发前至回收后。
- 推进中位数和 P90 来自常规运行，P90 在排序位置 $0.9(n-1)$ 线性插值，编号从 0 起。36 次样本对应第 32、33 个值的均值。相对变化用各自统计量之比减一，负值代表耗时降低。配对胜次是同一作业内候选比指定基线耗时更短的次数。`ratio_overlap`、`ratio_blocking` 则先逐作业相除再取中位数。
- 每个诊断样本先对每条主线程累计 96 步。`mpi_ms` 取各 rank 的投递、检测与等待之和的最大值，`blocking` 则计入两次 `Sendrecv`。`test_ms` 包含一轮遍历活动请求的开销，`wait_ms` 在非阻塞模式下为 `Waitall` 时间。分项各自取最大值，可能来自不同进程，不能直接相加。`halo_ms` 是非主线程在 Halo 屏障的平均等待，`step_ms` 是所有线程在步末屏障的平均等待。分段读钟会扰动短循环，诊断值不直接从常规计时里扣减。
- 每一步有 3 个进程切口，各双向发送一行。按发送请求和接收请求分别计，96 步的真实请求数为 $3\times2\times2\times96=1152$。`calls` 是四个主线程检测调用总数的跨区组中位数，`sweeps` 是检测轮数的中位数。`done_pct` 是各作业在 `Waitall` 前由 `MPI_Test` 检测到完成的真实请求数除以 1152 后的百分比中位数。重复检查同一未完成请求只增加调用次数。

### 先筛选，再复测

1. [扫描](../evidence/mixed-progress/scan/summary.csv)采用 24 个独立作业，对照 `blocking`、`overlap`、K=1、4、16、64。每个算例按 6 种平衡顺序轮换，每个模式在每个位置出现 4 次，任一有序相邻模式对出现 4 次。各规模和布局单独统计。下图的颜色表示相对未轮询重叠版的变化。
2. 小网格在每个布局把候选 P90 除以阻塞和重叠两者中较低的 P90，选择两种布局里最差比值最小的 K。排除无检测的 K=64。大网格只按 DRNR 选，把候选推进中位数、P90、MPI 用时分别除以对应重叠版结果，选择三个比值中最大值最小的 K。筛出的 **K=16 和 K=1** 只是待复核的候选。特别是大网格 K=1 在扫描时将 DRNR 的 MPI 用时降低 13.44%，推进中位数仍升高 1.46%。
3. [首轮验证](../evidence/mixed-progress/confirm/summary.csv)锁定两个 K 后另跑 36 个作业，每 6 个作业覆盖三模式全部排列。离线顺序核对发现每个算例在四个算例位置分别出现 8～10 次。模式排列已经平衡，算例位置仍有偏差。保留首轮全部数据，不用这一批重选 K。
4. [位置均衡复测](../evidence/mixed-progress/repeat/summary.csv)另跑 36 个作业。只调整算例位置的轮换偏移，每个算例在每个位置恰好 9 次，三个模式在各自的三个位置恰好 12 次，模式间每种有向相邻组合也恰好 12 次。两轮验证均保留区组配对和 6 个连续批次的结果。逐批剔除时用剩余 30 个样本重算统计量，观察变化方向是否依赖一批数据。这个范围用于检查敏感性，不能当作置信区间。两个批次的机器状态也可能不同，无法单独归因于顺序。

![筛选阶段的耗时和请求完成比例](../evidence/mixed-progress/performance.png)

小网格 K=64 的检测次数为 0，DRNR 的 P90 仍比 `overlap` 低 15.14%，RNDR 却高 10.56%。该对照使用轮询版的分支和代码布局，未实际执行 `MPI_Test`。单批变化可能混入代码路径、机器负载和运行次序等影响，不能只用一次扫描判断轮询是否有效。


## 数值与工程验收

[验证日志](../evidence/mixed-progress/validation.log) · [主矩阵测试](../tests/mixed_parallel.cpp) · [实测网格热量核验](../tests/mixed_progress_heat.cpp) · [96 步收支结果](../evidence/mixed-progress/heat.csv)

**构建与复现**　严格 Release 全套 133 项通过，单独启用 MPI 和 OpenMP 的混合边界各 11 项，纯串行 20 项。开启 SIMD 的 Release 和 ASan + UBSan 的 Debug 各通过相关 13 项，另跑 8×1 数值检查。从 cc4eae7 的干净快照重新构建，混合边界 30 项通过。四个间隔的示例和解析表逐字节匹配，非法输入均被拒绝。离线复算的 8 张统计表、2 幅图与另跑的 96 步热量表逐字节匹配存档。

**主矩阵**　固定 `blocking`、`split`、`overlap` 和 `poll`（K=1）四种模式，取 1×8、2×4、3×2、4×2、4×1、8×1。每个配置、模式有 81 种边型 × 4 档高度 × 4 档步数，加 3 组各 201 个热量状态和 9 次连续推进检查。每种 1908 对，合计 45,792 对双层场。另用 65 列、$66PT+1$ 行（P 个进程、每进程 T 个线程）分别跑 K=4、16、64、INT_MAX，常规与诊断各试 3、6 步，另核对 96 对场。共 **45,888 对**，相对串行最大绝对差 0，限值 $10^{-12}$。覆盖单行、双行、空线程、两侧热点、奇偶步、超长间隔、参数冲突与跨 rank 间隔不一致。回归对调用数和检查轮数核对可行范围，不假定请求一定在某一次检测时完成。

**解析与守恒**　四个实测间隔在 4×2 下的解析解表均与[串行结果](../evidence/mixed/convergence.csv)一致。最大误差和加权 L₂ 的末档联合细化阶分别为 2.00012 与 2.00049。每个间隔另在四种八核组合核对 90° 旋转，最大差 $3.55\times10^{-15}$。主矩阵的 14,400 个全域热量步，最大单步残差约 $5.14\times10^{-15}$，最大累计残差约 $2.39\times10^{-14}$。按线程切口计入导热功率，1212 次非空子域核验最大残差约 $3.09\times10^{-15}$。均小于单步、子域 $10^{-12}$ 与累计 $10^{-11}$ 的阈值。

**大网格实际触发检测的检查**　部分小尺寸正确性算例没有足够的独立行。为覆盖真正调用 `MPI_Test` 的情形，另在与两轮复测相同的四组网格、初温、边界和 K 上运行。每个时间步每个 rank 都要求主线程检测次数为正、其他线程检测次数为 0。单步回收当前层与旧层，与独立串行推进比对。用[旧层边界功率](../tests/mixed_heat.hpp)计算恒温端反力、给定梯度和对流通量，按半控制体及角点补偿积分。检验

$$
R_m=E^{m+1}-E^m+\Delta t P^m_{\rm out},\qquad
D_m=E^{m+1}-E^0+\Delta t\sum_{j=0}^{m}P^j_{\rm out}.
$$

4 例各 96 步共 384 步，双层最大差 0，最大 $|R_m|$ 为 $3.83\times10^{-15}$，最大 $|D_m|$ 为 $3.55\times10^{-15}$。逐步回收只用于守恒核验，性能试验连续推进 96 步，仅在结束后汇集。CTest 日常检查各取 4 步，完整 96 步命令如下。本次消毒器关闭泄漏检测，未运行 ThreadSanitizer。

## 从干净源码复现

使用 Ubuntu 24.04、C++17、CMake ≥3.22、Ninja、OpenMP、Open MPI 和 Python ≥3.10，在项目根目录打开 Bash。混合边界 CTest 及下方样例需要 4 个 MPI 槽，8×1 和旋转另需 8 个槽。`--exchange poll --poll-rows K` 放在 `uniform`、`verify` 或 `limit` 前。`limit` 仅查询稳定步长。`cmp` 应无输出。

```bash
set -e
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 4
ctest --test-dir "$b" -R '^mixed_' --no-tests=error --output-on-failure
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE
args=(uniform 33 17 0.0001 25 D:20 R:2:0 N:4 R:2:10)
"$b/heat2d_mixed" "${args[@]}" > "$b/serial.csv"
for k in 1 4 16 64; do
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange poll --poll-rows "$k" \
    "${args[@]}" > "$b/poll-$k.csv"
  cmp "$b/serial.csv" "$b/poll-$k.csv"
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange poll --poll-rows "$k" \
    verify > "$b/eigen-$k.csv"
  cmp evidence/mixed/convergence.csv "$b/eigen-$k.csv"
  echo "Matched K=$k CLI and eigen"
done
OMP_WAIT_POLICY=PASSIVE mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 > "$b/heat.csv"
cmp evidence/mixed-progress/heat.csv "$b/heat.csv"
```

额外的八进程和坐标旋转检查如下。若更换编译器或数学库，按误差阈值对比，存档逐字节一致性只在本机同环境核验。

```bash
OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE mpirun --bind-to none -n 8 "$b/mixed_hybrid_tests"
for k in 1 4 16 64; do
  python3 -B tests/mixed_rotation.py "$b" --exchange poll --poll-rows "$k" > "$b/rot-$k.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$b/rot-$k.csv"
done
```

离线复算只需 Python 标准库。两张图使用 Matplotlib 和微软雅黑或 Noto Sans CJK 字体，按实际情况选择已安装所需包的解释器。

```bash
python3 -B tests/mixed_progress_records.py -v
d=evidence/mixed-progress
out="$b/replay-progress"
python3 -B scripts/mixed_progress_report.py "$d/scan" "$out/scan"
python3 -B scripts/mixed_progress_report.py "$d/confirm" "$out/confirm" --screen "$out/scan/summary.csv"
python3 -B scripts/mixed_progress_report.py "$d/repeat" "$out/repeat" --screen "$out/scan/summary.csv" --repeat
for phase in scan confirm repeat; do
  for file in summary.csv batches.csv; do
    cmp "$d/$phase/$file" "$out/$phase/$file"
  done
done
cmp "$d/repeat/robustness.csv" "$out/repeat/robustness.csv"
cmp "$d/confirm/robustness.csv" "$out/confirm/robustness.csv"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_progress_plot.py \
  "$out/scan/summary.csv" "$out/performance.png"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_progress_plot.py \
  "$out/confirm/summary.csv" "$out/confirm.png" --repeat "$out/repeat/summary.csv"
```

重新实测时用 `lscpu -e=CPU,CORE` 选取八个独立核心，避免同时运行其他计算任务。下面命令写入临时构建目录，扫描阶段自动选 K，在两个新批次中固定选值。`--repeat` 切换到算例位置完全均衡的顺序。若本机筛选结果不同，应按新的选择解读表格。专门的 96 步热量回归固定核对本报告的 K=16 与 K=1。

```bash
dst=$(mktemp -d "$b/progress.XXXXXX")
cpus=(0 2 4 6 8 10 12 14)
python3 -B scripts/mixed_progress_run.py "$b" "$dst/scan" --cpus "${cpus[@]}"
python3 -B scripts/mixed_progress_report.py "$dst/scan" "$dst/scan"
for phase in confirm repeat; do
  opts=(--screen "$dst/scan/summary.csv")
  if [[ "$phase" == repeat ]]; then opts+=(--repeat); fi
  python3 -B scripts/mixed_progress_run.py "$b" "$dst/$phase" --cpus "${cpus[@]}" "${opts[@]}"
  python3 -B scripts/mixed_progress_report.py "$dst/$phase" "$dst/$phase" "${opts[@]}"
done
```
