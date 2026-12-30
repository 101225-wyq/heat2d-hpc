# 混合边界小网格的慢轮来自哪里？

**H71～H72 · 2026-12-27 · 实现 70ebfef**　固定 4 个 MPI 进程、每进程 2 个 OpenMP 线程，256×256 个区间（257×257 节点），连续 96 步。重点是左壁恒温、右壁对流、下壁给定外法向梯度、上壁对流的 DRNR。旋转 90° 的 RNDR 用于检验结论能否跨布局使用。

**本机小网格 DRNR 推荐显式试用 `--exchange direct --poll-rows 16`。** 两轮独立实测相对 `recv` 同时降低了推进中位数、P90 和诊断 MPI 用时。额外移交四行的 `shift` 没能稳定降低 P90。RNDR 的长尾没有同样的收益，默认仍为 `blocking`。

![小网格 DRNR 推进时间与收发、同步诊断](../evidence/mixed-tail/comparison.png)

后续[固定 CPU 集合的进程与线程换位](mixed-pin.md)复查了 rank 3 线程 1 的现象，并按实际工作行数与作业分组对照。

## 优化前后，常规计时与独立诊断

下表均为 DRNR，单位 ms。中位数和 P90 来自无逐步计时的常规运行。MPI 用时为独立诊断时每进程累计投递、轮询、等待之和的最大值，再取跨作业中位数。括号内变化均相对本轮 `recv`。

| 轮次 | 模式 | 推进中位数 | 推进 P90 | MPI 用时中位数 |
|---|---|---:|---:|---:|
| 首轮 | blocking | 2.098 (+5.58%) | 2.998 (+2.33%) | 1.104 (+22.35%) |
| 首轮 | poll | 2.048 (+3.07%) | 2.819 (-3.79%) | 0.849 (-5.94%) |
| 首轮 | recv | 1.987 | 2.930 | 0.902 |
| 首轮 | staged | 2.188 (+10.13%) | 2.976 (+1.58%) | 0.859 (-4.76%) |
| 首轮 | direct | 1.863 (-6.21%) | 2.550 (-12.98%) | 0.795 (-11.90%) |
| 首轮 | shift | 1.958 (-1.46%) | 3.065 (+4.58%) | 0.853 (-5.51%) |
| 复测 | blocking | 1.925 (+5.88%) | 2.717 (+8.10%) | 0.800 (+26.92%) |
| 复测 | poll | 1.770 (-2.64%) | 2.711 (+7.86%) | 0.553 (-12.21%) |
| 复测 | recv | 1.818 | 2.513 | 0.630 |
| 复测 | staged | 1.808 (-0.53%) | 2.583 (+2.79%) | 0.750 (+19.07%) |
| 复测 | direct | 1.639 (-9.86%) | 2.365 (-5.91%) | 0.564 (-10.47%) |
| 复测 | shift | 1.581 (-13.05%) | 2.517 (+0.14%) | 0.629 (-0.17%) |

- **配对和敏感性**　`direct` 分别在 50/72、46/72 对作业内快于 `recv`。每次去掉连续的一批 6 个作业并重算，首轮中位耗时变化范围为 −8.35% 至 −5.08%，P90 为 −14.21% 至 −11.32%。复测分别为 −10.57% 至 −7.05% 和 −7.13% 至 −2.45%。这些范围用于检查对批次的敏感性，不是统计置信区间。可复查[首轮配对结果](../evidence/mixed-tail/first/compare.csv)与[复测配对结果](../evidence/mixed-tail/repeat/compare.csv)。
- **对另外两条基线**　相对 `poll`，`direct` 两轮中位耗时降低 9.01%、7.42%，P90 降低 9.55%、12.77%。复测 MPI 用时升高 1.99%，不能推断所有通信指标都改善。相对默认 `blocking`，推进中位数降低 11.17%、14.86%，P90 降低 14.96%、12.96%。
- **跨布局检查**　RNDR 的 `direct` 相对 `recv` 中位耗时降低 8.06%、10.08%，但 P90 首轮升 10.96%，复测降 0.03%。因此不启用按网格大小统一切换的策略。

## 慢轮里哪些等待增加最多？

按每轮、每个模式**诊断推进时间**分别排序，比对较快的 36 次和最慢的 8 次。下表是每组内的中位数，单位 ms。收发等待是 4 个主线程的均值，屏障是全部 8 个线程的均值。计算列取各线程累计计算时间最大值。各项可以重叠。

| 轮次 | 模式 | 诊断分组 | 推进 | 接收等待 | 发送剩余等待 | Halo 屏障 | 步末屏障 | 最长计算 |
|---|---|---|---:|---:|---:|---:|---:|---:|
| 首轮 | staged | 快 36 | 1.797 | 0.213 | 0.065 | 0.367 | 0.103 | 1.187 |
| 首轮 | staged | 慢 8 | 2.978 | 0.783 | 0.206 | 0.838 | 0.130 | 1.777 |
| 首轮 | direct | 快 36 | 1.639 | 0.171 | 0.061 | 0.000 | 0.362 | 1.195 |
| 首轮 | direct | 慢 8 | 3.189 | 1.195 | 0.229 | 0.000 | 1.065 | 2.152 |
| 复测 | staged | 快 36 | 1.672 | 0.135 | 0.061 | 0.306 | 0.099 | 1.184 |
| 复测 | staged | 慢 8 | 3.382 | 1.179 | 0.230 | 1.095 | 0.152 | 1.878 |
| 复测 | direct | 快 36 | 1.570 | 0.147 | 0.054 | 0.000 | 0.315 | 1.165 |
| 复测 | direct | 慢 8 | 2.746 | 0.890 | 0.166 | 0.000 | 0.906 | 2.111 |

1. **接收等待的增幅更大。** 用 `staged` 保留原有分工和两道屏障。复测从快组到慢组，接收等待由 0.135 增至 1.179 ms，发送剩余等待由 0.061 增至 0.230 ms，Halo 屏障由 0.306 增至 1.095 ms。计算本身也变慢。邻居延迟到达和本地计算不均都可能体现为等待，数据不足以把差值解释为链路传输成本。
2. **去掉中间屏障后，部分等待移到步末。** 比较全部 72 个作业，`staged → direct` 两轮的平均线程同步用时中位数分别为 0.592 → 0.524 ms 和 0.569 → 0.384 ms。复测步末屏障从 0.106 增至 0.384 ms，但 Halo 屏障从 0.458 降为 0。单纯拆分等待的 `staged` 相对 `recv` 两轮 P90 都上升。把边缘交给主线程之后，`direct` 相对 `staged` 的 P90 则分别下降 14.33%、8.46%。
3. **继续移交行数会改变负载和轮询机会。** `shift` 复测同步时间中位数进一步降至 0.336 ms，但最长计算时间中位数由 1.199 增至 1.310 ms。两轮 P90 均高于 `direct`。仅用线程等待来选方案容易遗漏最慢线程的影响。
4. **慢轮没有集中指向一种抢占现象。** 两轮各取 8 个 `staged` 慢轮，16 次中仅 1 次记录到 Linux 非自愿上下文切换，`direct` 也是 1/16。`staged` 接收等待最长的进程在首轮为 rank 0、1、2、3 各 3、2、0、3 次，复测为 0、2、3、3 次。两轮 `direct` 慢轮中 rank 3 的线程 1 各有 4 次计算最慢，值得后续交换 CPU 绑定复核。这里没有测得宿主机调度、CPU 频率或缓存失效，无法排除它们。
5. **常规与诊断的慢轮不能一一对应。** `direct` 每轮 8 个最慢诊断样本中，只有 1 个、3 个的同作业常规计时也在各自最慢的 8 个中。诊断支持识别一类慢轮的伴随现象，不能用来解释某个常规样本具体在哪个时间步停顿。详见[首轮分组](../evidence/mixed-tail/first/groups.csv)、[复测分组](../evidence/mixed-tail/repeat/groups.csv)与[复测逐轮记录](../evidence/mixed-tail/repeat/traces.csv)。

## 如何把收、发和同步分开

[求解器实现](../src/mixed_hybrid.cpp) · [诊断接口](../include/heat2d/mixed_hybrid.hpp) · [Halo 投递顺序](../src/mpi_halo.hpp)

上轮[小网格专场](../evidence/mixed-light/small/workers.csv)的 DRNR `recv` 诊断中，按诊断推进耗时排序，较快 36 次与最慢 8 次的最慢进程等待中位数分别为 0.301 和 1.778 ms，非主线程平均 Halo 屏障等待中位数分别为 0.484 和 1.532 ms。单次 `MPI_Waitall(4)` 的用时无法区分接收与发送。本轮保留原始实现，加入同批拆分对照。

| 模式 | 检查范围 | 收发等待及边缘分工 | 每步线程屏障 |
|---|---|---|---:|
| `blocking` | 无 | 两次 `MPI_Sendrecv` 后更新名义行块 | 2 |
| `poll` | 收发 | 独立行后统一等待四槽，每线程处理自己的切口行 | 2 |
| `recv` | 接收 | 同上，作为本轮主要基线 | 2 |
| `staged` | 接收 | 先等两个接收槽，紧接着等两个发送槽，保留原分工 | 2 |
| `direct` | 接收 | 接收完成后主线程独自更新所有切口行，再等发送 | 1 |
| `shift` | 接收 | 在 `direct` 的基础上将主线程末尾四条独立行交给线程 1 | 1 |

轮询间隔均为 16 行，最后一个分段后不再轮询。拆分前后发送的内容、消息数、行切分与数值离散保持不变。名义上 4 个主线程各有 33、31、31、31 条独立行，`shift` 时变为 29、27、27、27 条。移交量的一般表达式为主线程名义行数整除 8 后与 4 取较小值。实际线程数为 1 或只有单进程时不移交。在首进程上，`shift` 同时将最多可用的检查点从 2 降至 1，不能只把差异解释为行数变化。

### 为什么可以少一次屏障

旧层的整行先收后发，`requests[0:2]` 对应两侧接收，`requests[2:4]` 对应发送。各线程先读本进程拥有的旧层节点，写入新层的互斥行。`direct` 和 `shift` 只有初始化 MPI 的主线程在接收完成后读取 Halo，其他线程直接去步末屏障。因此无需在中间向其他线程发布 Halo。主线程写入的边缘结果在新层，发送中的旧层保持只读。若一个分区仅有一行且两侧都依赖 Halo，这行等待两个方向后只计算一次。所有发送必须在步末屏障前完成，所有线程到齐后才交换缓冲。单进程走原有无通信路径。

按 [MPI 4.1 完成语义](https://www.mpi-forum.org/docs/mpi-4.1/mpi41-report/node74.htm)和[多请求等待](https://www.mpi-forum.org/docs/mpi-4.1/mpi41-report/node76.htm)，等接收时发送也可能前进。对照本机 [Open MPI 4.1.6 等待实现](https://github.com/open-mpi/ompi/blob/v4.1.6/ompi/request/req_wait.c#L178-L223)及[请求回收](https://github.com/open-mpi/ompi/blob/v4.1.6/ompi/request/req_wait.c#L283-L346)，第二段只反映剩余发送完成等待与调用开销。接收等待也只包含轮询后的剩余时间。上游仅作源码阅读，未复制或重编。`direct` 同时改变了边缘分工、发送等待时点和屏障次数，无法把全部变化单独归给某一次屏障。

## 实验方法

- [环境](../evidence/mixed-tail/first/environment.txt)为 AMD Ryzen 9 8945HX、WSL2 Ubuntu 24.04、Open MPI 4.1.6、G++ 13.3，C++17 Release，`-O3 -DNDEBUG -ffp-contract=off`，关闭项目 SIMD。八个线程分别绑定 WSL 报告的八个不同核心 CPU 0、2、4、6、8、10、12、14，检查绑定，`OMP_DYNAMIC=FALSE`、`OMP_WAIT_POLICY=ACTIVE`。每次启动前观察 0.4 s，平均忙占比 ≤5%、单核峰值 ≤25% 才运行，最多 30 次。本轮最多尝试 6 次。保留全部样本。
- [物理设置](../tools/mixed_cases.hpp)沿用单位正方形，$\alpha=k=1$，$T_0=20+40\sin(\pi x)\sin(\pi y)$，$\Delta t=1/(8N^2)$。DRNR 按左、右、下、上分别为恒温 20、对流系数 2 环境 0、外法向温度梯度 4、对流系数 2 环境 10。RNDR 逆时针旋转 90°，边界参数同时旋转。
- [作业顺序](../scripts/mixed_tail_run.py)为两轮各 72 个独立 MPI 作业，每作业 2 个布局各跑 6 个模式，按六种平衡次序轮换。每轮内每个布局的每个有序相邻模式对出现 12 次。每种顺序和算例位置、常规与诊断先后的每个组合出现 3 次。复测修改算例、模式和诊断顺序。合计 1728 次常规、1728 次诊断，均从同一初温重置，先预热 8 步，正式连续推进 96 步。常规时间取各进程推进墙钟的最大值，包含参数检查、投影、建队、通信、计算和同步，排除启动、分发、回收和串行核对。`total_ms` 另计分发回收。每次核对第 95 和 96 步。
- [逐线程采样](../tools/mixed_hybrid_bench.cpp)用 `:trace` 显式启用，旧 CSV 入口保持可用。每个线程在整个时间循环前后采样 Linux `getrusage(RUSAGE_THREAD)` 与 `CLOCK_THREAD_CPUTIME_ID`。`cpu_gap_ms` 记录一个作业内各线程循环墙钟减线程 CPU 时间的最大值。取样边界并不完全同时，接近零的微小负值应按测量误差理解。各项等待先逐线程累计再求均值。`sync_ms` 在同一个工作线程先把两道屏障相加，跨线程平均后才统计中位数。`mpi_ms` 取进程最大值，`recv_ms` 与 `send_ms` 仅在三种拆分模式中有意义，其他模式的 0 代表未拆分。`wait_ms` 包含等待调用，不包含投递与轮询。
- [离线统计](../scripts/mixed_tail_report.py)的 P90 使用排序后第 64 和 65 个值按 0.1 和 0.9 加权。相对变化按同轮统计量之比减一。配对胜次按同作业中单次推进用时计算。`groups.csv` 按诊断时间分组，`traces.csv` 标出诊断分组和同作业常规慢轮标记。诊断只在每次 96 步结束后汇总，逐轮记录的粒度是一次完整求解。

## 数值与工程验收

[验证日志](../evidence/mixed-tail/validation.log) · [热量核验](../evidence/mixed-tail/heat.csv) · [数值和请求测试](../tests/mixed_parallel.cpp) · [顺序、时长和分组复核](../tests/mixed_tail_records.py)

1. 计时前核对三种新模式的解析解与旋转。收敛表逐字节匹配[串行基准](../evidence/mixed/convergence.csv)，末档最大误差和加权 L₂ 联合细化阶为 2.00012、2.00049。1×8、2×4、4×2、8×1 旋转最大差 $3.55\times10^{-15}$。
2. 10 种模式、6 种进程线程组合（1×8、2×4、3×2、4×2、4×1、8×1），含 81 种边型、单行分区、空线程、奇偶步、非法参数和跨进程不一致。主矩阵及间隔回归共 $10\times6\times1908+7\times6\times16=115152$ 对双层场，最大差 0。36,000 个热量步的单步、累计最大残差分别为 $5.14\times10^{-15}$ 和 $2.39\times10^{-14}$，3030 个非空名义子域最大残差 $3.09\times10^{-15}$。子域按原名义块积分以验证界面通量，另查实际执行行数和归属。热量限值为单步和子域 $10^{-12}$、累计 $10^{-11}$。
3. [逐步回收复核](../tests/mixed_progress_heat.cpp)使用 `poll`、`recv` 及三种新模式，两种边界、256 与 1024 区间各 96 步，总计 1920 步。以旧层净外流功率计算 $E^{m+1}-E^m+\Delta t P^m_{out}$ 和从初值起的累计偏差，含恒温端反力、外法向梯度、对流和角点权重。双层最大差 0，单步、累计最大残差分别为 $3.83\times10^{-15}$、$3.55\times10^{-15}$。该逐步测试不用于测速，1024 区间只做了数值核验。
4. PMPI 探针独立检查收发投递与等待的地址、组长、次数和顺序。在临时副本仅将 `staged` 调换为先等发送，4×2 运行按预期触发 `probe.valid`，说明即使两次调用总数正确，测试也能发现方向错置。基准二进制未链接探针。
5. 严格 Release 全套 147 项，纯串行 20 项，MPI 和 OpenMP 单独构建各 11 项混合边界测试，启用 SIMD 的 Release 与 ASan + UBSan 的 Debug 各 27 项相关测试，全部通过。消毒器关闭泄漏检测，未运行 ThreadSanitizer。干净源码 70ebfef 重建后混合边界 44 项通过。三种模式的示例和热量表逐字节匹配，离线重算 8 张表和图均与存档相符。多个构建并发复验时，原有 hybrid_reference 用时 239.65 秒，接近 240 秒的限时。若整套测试超时，可在空闲时用 `ctest --test-dir build-par -R "^hybrid_reference$" --output-on-failure` 单独复查。所有性能采集均在这些并发回归前结束。

## 从源码复现

使用 Ubuntu 24.04、C++17、CMake ≥3.22、Ninja、Open MPI、OpenMP 和 Python ≥3.10。在仓库根目录按顺序执行下面的 Bash 命令。CTest 需要至少四个进程槽。主机和数学库变化时先核对误差阈值，逐字节比较只在本机相同环境验收。

```bash
set -e
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 4
ctest --test-dir "$b" -R '^mixed_' --no-tests=error --output-on-failure -j 12
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
args=(uniform 33 17 0.0001 25 D:20 R:2:0 N:4 R:2:10)
"$b/heat2d_mixed" "${args[@]}" > "$b/serial.csv"
for mode in staged direct shift; do
  run=(mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" --poll-rows)
  "${run[@]}" 1 verify > "$b/eigen-$mode.csv"
  cmp evidence/mixed/convergence.csv "$b/eigen-$mode.csv"
  for k in 1 16; do
    "${run[@]}" "$k" "${args[@]}" > "$b/$mode-$k.csv"
    cmp "$b/serial.csv" "$b/$mode-$k.csv"
  done
  mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$mode" > "$b/heat-$mode.csv"
  cmp evidence/mixed-progress/heat.csv "$b/heat-$mode.csv"
  echo "Matched $mode eigen, two CLI intervals and full heat audit"
done
```

上述 `cmp` 对比串行解析表和已有热量收支表。若有八个进程槽，可接着核对 8×1 及旋转。

```bash
OMP_NUM_THREADS=1 mpirun --bind-to none -n 8 "$b/mixed_hybrid_tests"
for mode in staged direct shift; do
  python3 -B tests/mixed_rotation.py "$b" --exchange "$mode" --poll-rows 1 > "$b/rot-$mode.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$b/rot-$mode.csv"
done
```

下面从原始记录离线复算。绘图需要 Matplotlib 和中文字体，请按本机环境修改解释器路径。跨环境时图片可能有字体差异。

```bash
d=evidence/mixed-tail
out="$b/replay-tail"
python3 -B tests/mixed_tail_records.py -v
for phase in first repeat; do
  opts=()
  if [[ "$phase" != first ]]; then opts=("--$phase"); fi
  python3 -B scripts/mixed_tail_report.py "$d/$phase" "$out/$phase" "${opts[@]}"
  for table in summary groups compare traces; do
    cmp "$d/$phase/$table.csv" "$out/$phase/$table.csv"
  done
done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_tail_plot.py \
  "$out/first/summary.csv" "$out/repeat/summary.csv" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
echo "Matched eight CSVs and figure"
```

重新计时前，按 `lscpu -e=CPU,CORE` 选择八个可用的独立核心。运行期间避免其他计算任务，保留原始存档。

```bash
dst=$(mktemp -d "$b/tail.XXXXXX")
cpus=(0 2 4 6 8 10 12 14)
for phase in first repeat; do
  opts=()
  if [[ "$phase" == repeat ]]; then opts=(--repeat); fi
  python3 -B scripts/mixed_tail_run.py "$b" "$dst/$phase" --cpus "${cpus[@]}" "${opts[@]}"
  python3 -B scripts/mixed_tail_report.py "$dst/$phase" "$dst/$phase" "${opts[@]}"
done
```
