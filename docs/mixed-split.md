# 固定轮询后，内侧和外侧进程各移交多少行

**结论**　2026-12-27，在原始 4×2 绑核下测试了九组分配，保留当前默认。筛选选中内侧移交 8 行、外侧移交 0 行。相对同一内核下内外各移交 8 行，候选在首批中位耗时降低 0.26%，P90 增加 5.33%。复测中位耗时增加 10.54%，P90 降低 1.34%。四个 95% 区间都跨零。其余组合也没有一组在两批都同时缩短两项耗时。

![九种行分配相对内外各移交八行的耗时节省，框内为预先选定的候选](../evidence/mixed-split/comparison.png)

## 怎样只改变负载分配

[上次实验](mixed-cut.md)发现主线程更常晚到时，适当移出独立行可能有益。但 rank 0 原有 33 条独立行，K=16 时若第一次检查未完成，它还能在第 32 行后轮询。移出 4 或 8 行就少一次机会。为排除这个混杂因素，这次九组均只允许在前 16 条独立行完成后检查一次接收。

**记法**　(i, o) 依次表示有两个邻居的内侧进程和只有一个邻居的外侧进程各移交多少条独立行。移交发生在每个进程的两个 OpenMP 线程之间。MPI 分区、发送内容、切口位置和进程编号都不变。选项 `--exchange direct-i8-o0 --poll-rows 16` 对应 (8, 0)。

| rank | 主线程 / 同伴 CPU | 主线程独立行 | 同伴独立行 | 主线程另算切口行 | 每步 MPI_Test |
|---|---|---:|---:|---:|---:|
| 0 外侧 | 0 / 2 | 33 − o | 31 + o | 1 | 1 |
| 1 内侧 | 4 / 6 | 31 − i | 31 + i | 2 | 2 |
| 2 内侧 | 8 / 10 | 31 − i | 31 + i | 2 | 2 |
| 3 外侧 | 12 / 14 | 31 − o | 32 + o | 1 | 1 |

- [枚举与配额](../include/heat2d/mixed_hybrid.hpp)把九种配置按内侧优先排列。[advance_mixed_hybrid](../src/mixed_hybrid.cpp)先检查各进程的完整选项一致，再按是否有上下两个邻居确定本进程配额。九组在 AVX2 上共用同一个 direct_tuned 循环，切口行向量化与水平物理边界优化均开启。
- 在 advance_team 中，主线程独立区间的尾部交给同伴，两个半开区间的共同分界向前移动。两线程都按主线程原始块大小算 `min(请求量, primary_count/4)`，先取整再限幅。目标问题中 0、4、8 都足额生效。主线程仍负责 MPI、收齐后计算切口和完成发送，末尾保持一次步屏障。每步读旧层、写新层，各行只更新一次。
- poll_work 仅检查真实接收请求，跳过发送和 MPI_PROC_NULL。九组主线程均剩 23～33 条独立行，满足严格大于 16 的检查条件。其他网格若主线程只剩 K 行或更少，则没有检查点。其他线程数不移交，单进程无需通信。求解器在无法使用 AVX2 时保留配额并退回普通 direct 内核，性能程序直接拒绝该环境。本轮性能结论仅适用表中配置。

[PMPI 独立审计](../tests/mixed_parallel.cpp)对无 profile 调用包装 MPI_Test 和等待函数，逐步检查请求槽、重复访问及完成顺序。固定九组每次 96 步均有 384 个进程检查点，按 rank 共调用 96、192、192、96 次，合计 **576 次**。[审计表](../evidence/mixed-split/poll.csv)中旧 direct-tuned 为 666 次，额外 90 次均来自 rank 0。旧 direct-balance 也是 576 次。旧版第二次检查是否发生取决于请求状态，90 是这次审计的观测值。独立的 [plain 计时程序](../tools/mixed_hybrid_bench.cpp)不带包装或采样。固定调用次数不能固定通信完成时刻、MPI 内部进展量或等待时间。

## 实测及判断

下表每格为 **中位耗时 / P90**，单位 ms，按 96 步一次推进统计。前九行共用固定轮询内核，(0, 0) 衡量不移交，(8, 8) 对应上一轮的统一移交量。后两行保留旧实现作工程对照。旧版与新版本的代码路径不同，无法用它们之间的耗时差直接估算一次 MPI_Test 的成本。

| 内侧、外侧 | 筛选，每组 144 次 | 首批，每组 264 次 | 复测，每组 264 次 |
|---|---:|---:|---:|
| (0, 0) | 1.2383 / 1.6364 | 1.2378 / 1.7032 | 1.2232 / 1.7454 |
| (0, 4) | 1.2123 / 1.6548 | 1.2917 / 1.7919 | 1.2940 / 1.8110 |
| (0, 8) | 1.2269 / 1.7601 | 1.2738 / 1.8010 | 1.2446 / 1.7796 |
| (4, 0) | 1.2929 / 1.7834 | 1.2819 / 1.6944 | 1.2656 / 1.7608 |
| (4, 4) | 1.2546 / 1.7675 | 1.1837 / 1.6524 | 1.2658 / 1.6714 |
| (4, 8) | 1.3058 / 1.7517 | 1.2769 / 1.6832 | 1.2894 / 1.7508 |
| **(8, 0)** | 1.1278 / 1.7127 | 1.2945 / 1.7727 | 1.2677 / 1.6382 |
| (8, 4) | 1.2526 / 1.6098 | 1.2811 / 1.6658 | 1.2835 / 1.6244 |
| (8, 8) | 1.1690 / 1.7520 | 1.2979 / 1.6830 | 1.1468 / 1.6605 |
| 旧 direct-tuned | — | 1.2289 / 1.7666 | 1.3093 / 1.7753 |
| 旧 direct-balance | — | 1.2975 / 1.6932 | 1.1892 / 1.7785 |

[筛选记录](../evidence/mixed-split/selection.csv)以 (8, 8) 为参照，算出中位数比值和 P90 比值，在另外八组中选两个比值的较大者最小的一组。平手按比值之和、再按模式名。筛选批的 (8, 0) 分别节省 3.53% 和 2.25%。[采集程序](../scripts/mixed_split_run.py)在两个确认批启动前就写入了 [choice.txt](../evidence/mixed-split/choice.txt)。下面只检验这个候选。

| (8, 0) 相对各基准节省的百分比 | 首批中位 | 首批 P90 | 复测中位 | 复测 P90 |
|---|---:|---:|---:|---:|
| 固定 (8, 8) | +0.26% | −5.33% | −10.54% | +1.34% |
| 固定 (0, 0) | −4.58% | −4.08% | −3.64% | +6.14% |
| 旧 direct-balance | +0.23% | −4.70% | −6.60% | +7.89% |
| 旧 direct-tuned | −5.34% | −0.34% | +3.18% | +7.73% |

节省比例按 100 × (基准耗时 − 候选耗时) / 基准耗时计算，正值更快。[逐项差值、区间与两个时段](../evidence/mixed-split/savings.csv)给出的 (8, 0) 对 (8, 8) 的首批中位及 P90 区间为 [−15.78%, +7.18%]、[−11.77%, +2.20%]，复测为 [−17.81%, +2.83%]、[−8.09%, +8.03%]。数据也不能证明两者等效。

**为什么不据此改默认**

1. 按每个 MPI 作业内的 6 次求解取中位数，再配对比较，(8, 0) 只在首批 18/44、复测 17/44 个作业中快于 (8, 8)。作业内中位数之差的中位数分别为 −23.86、−40.35 µs（正为节省）。汇总 264 个值取分位数与先按作业取中位数回答的问题不同，首批整体的微小优势没有覆盖多数作业。
2. 探索性地看，(4, 4) 在首批两项都最快，复测时两项都落后于 (8, 8)。复测中位数最低的是 (8, 8)，P90 最低的是 (8, 4)。不把事后胜出者替换成已锁定候选。
3. [按内外侧拆分](../evidence/mixed-split/axes.csv)先取各格分位数，改变一个配额时对另一配额的三档等权平均。内侧 4 行相对 0 行两批平均节省 P90 88.7、51.0 µs，内侧 8 行为 58.2、137.6 µs，外侧 8 行为 1.0、−15.5 µs。内侧 4 行仅首批区间高于零，内侧 8 行仅复测高于零。交互量为 T(i,0)+T(0,o)−T(i,o)−T(0,0)，正值表示合用省时多于两者各自省时之和。(8, 8) 的 P90 交互量为 187.5、11.8 µs，区间均跨零。多组探索未校正多重比较。
4. 移交能让主线程更早进入接收等待，也会让同伴更晚到达屏障。以 rank 1 为例，移交 8 行后双方独立行从 31/31 变为 23/39。被提前的等待能否由同伴的计算覆盖，取决于邻居进展和两个线程的实际速度。此次已排除九组间的轮询次数变化，数据仍不足以将波动归因于特定线程、缓存或宿主调度。[后续实验](mixed-arrival.md)固定内侧 8 行，分别追踪外侧 0、4、8 行的接收确认和线程到达，另测外侧 8/4 行非对称分配。

## 计时与复算口径

- [环境](../evidence/mixed-split/first/environment.txt)为 WSL2 Ubuntu 24.04，Ryzen 9 8945HX，GCC 13.3，Open MPI 4.1.6，Release -O3，关闭浮点收缩。HEAT2D_SIMD=OFF 仍保留本实验专用 AVX2 行内核。每线程按上表调用 sched_setaffinity，OMP_WAIT_POLICY=ACTIVE。每次作业前采样 0.4 s，要求平均忙碌率 ≤5%、单核 ≤25%。124 个作业全部首次通过，最高平均 4.23%、最高单核 14.29%。门槛不能保证作业期间的宿主负载。
- [初值和边界](../tools/mixed_cases.hpp)用单位方板，N=256 个区间即 257×257 节点，α=k=1，h=1/256，Δt=h²/8。按左、右、下、上依次为定温 20、Robin (2, 0)、外法向梯度 4、Robin (2, 10)。同一初值热身 8 步后重新分发。每个进程用 MPI_Wtime 计推进区间，再用 MPI_MAX 取最慢进程的历时。排除初始化、分发、汇集与校验。所有有效慢轮都保留。
- 三批使用不同种子，各分两个时段。筛选 36 个独立 MPI 作业，每个 4 轮 × 9 组，共 1,296 次。首批与复测各 44 个新作业，每个 6 轮 × 11 组，各 2,904 次。每时段用正反 Williams 序列平衡轮内位置和前序组合，跨轮避免连续重复，跨轮前序没有完全平衡。作业内共享进程，不能把 7,104 次推进都当作独立样本。
- [统计代码](../scripts/mixed_split_report.py)按各批所有推进耗时计算中位数与 inclusive P90。每批分两个时段各自有放回重抽完整作业，同一次抽取对全部模式共用，重新求分位数和差值。3,000 次配对 bootstrap 取 2.5% 和 97.5% 分位。区间针对单个比较，不能外推到其它网格、拓扑或多机运行。

## 正确性与热量收支

[验证日志](../evidence/mixed-split/validation.log)对应算法与数据提交 `0263e16`。计时前先通过 27 项针对性检查、额外 8×1 和独立 PMPI 审计。9 组与两旧版均通过以下检查。

- 与串行逐节点对比。每次计时均检查第 95、96 步两个缓冲区，7,104 次最大绝对差为 0。另在目标问题上从同一初值分别连续推进 1 至 96 步，逐个前缀检查两层，同时逐步检查带计数路径。
- [独立热量公式](../tests/mixed_heat.hpp)按边半格、角四分之一格积分，以旧温度计算外向功率，包括定温热库在交角处的反力。单步检验 |Eⁿ⁺¹−Eⁿ+Δt Qⁿ|，累计检验 |Eᵐ−E⁰+ΣΔt Qⁿ|，阈值分别为 10⁻¹² 和 10⁻¹¹。[目标 DRNR](../evidence/mixed-split/heat.csv)最大单步 7.29×10⁻¹⁶、累计 9.71×10⁻¹⁶。四配置 × 96 步 × 11 版本共 4,224 个热量步，表格与历史基准一致。
- [解析解与加密](../evidence/mixed/convergence.csv)在 N=16、32、64、128 的结果与串行表逐字节一致，最后一级最大范数和 L2 阶分别为 2.00012、2.00049。[旋转对照](../evidence/mixed-hybrid/rotation-check.csv)最大差 3.56×10⁻¹⁵ 以内。
- 综合回归另含 1×8、2×4、3×2、4×2、4×1、8×1 共六种形状、每种 26 个模式，计 299,856 对场比较，最大差 0。93,600 个热量步最大单步残差 5.14×10⁻¹⁵，累计 2.39×10⁻¹⁴，7,878 个有效子块最大残差 3.09×10⁻¹⁵。Release 188/188，开启 SIMD、ASan + UBSan 各 24/24，后者关闭 MPI 退出时的泄漏检查。干净归档复建 25/25，计时二进制与三批指纹一致，四表及候选逐字节相同。

## 从仓库根目录复现

**离线复算**　使用 Python 3.12 标准库即可复算四张表和候选。最后两行绘图需要 Matplotlib 与中文字体，PNG 字节对比需相同版本与字体。

```bash
set -eo pipefail
d=evidence/mixed-split
out=build-par/split-replay
python3 -B tests/mixed_split_records.py -v
python3 -B scripts/mixed_split_report.py "$d" "$out"
for t in summary selection savings axes; do cmp "$d/$t.csv" "$out/$t.csv"; done
cmp "$d/choice.txt" "$out/choice.txt"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_split_plot.py "$out" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
```

**按作业配对**　以下输出为批次、作业内候选中位数更低的次数、作业数、配对节省的中位数（µs）。

```bash
PYTHONPATH=scripts python3 -B - <<'PY'
import mixed_split_report as r
from statistics import median
d = r.Path("evidence/mixed-split")
chosen = (d/"choice.txt").read_text().strip()
for phase in ("first", "repeat"):
    _, times, _ = r.load(d,phase)
    saved = [(median(x)-median(y))*1e6
             for x,y in zip(times[r.INCUMBENT],times[chosen],strict=True)]
    print(phase, sum(t>0 for t in saved), len(saved), round(median(saved),2))
PY
```

**重新构建并采集**　用 Bash、CMake、Ninja、Open MPI、OpenMP 和上述 CPU 集合。在空闲时段运行，避免同时编译或启动其它基准。新数据写入独立目录。下列 cmp 对应本机工具链，跨平台请按前述误差阈值核对。计时、候选和旧版的轮询完成数允许变化。

```bash
set -eo pipefail
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 6
ctest --test-dir "$b" --output-on-failure --no-tests=error -j 12
OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE OMP_PROC_BIND=FALSE \
  mpirun --bind-to none -n 8 "$b/mixed_hybrid_tests"
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=ACTIVE
fresh=$(mktemp -d "$b/split.XXXXXX")
mpirun --bind-to none -n 4 "$b/mixed_hybrid_tests" --split-audit 0 2 4 6 8 10 12 14 > "$fresh/poll.csv"
for mode in direct-i{0,4,8}-o{0,4,8} direct-tuned direct-balance; do
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" --poll-rows 16 verify > "$fresh/eigen-$mode.csv"
  cmp evidence/mixed/convergence.csv "$fresh/eigen-$mode.csv"
  mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$mode" --cpus 0 2 4 6 8 10 12 14 > "$fresh/heat-$mode.csv"
  cmp evidence/mixed-split/heat.csv "$fresh/heat-$mode.csv"
  OMP_WAIT_POLICY=PASSIVE python3 -B tests/mixed_rotation.py "$b" --exchange "$mode" --poll-rows 16 > "$fresh/rot-$mode.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$fresh/rot-$mode.csv"
done
cp "$fresh/heat-direct-i0-o0.csv" "$fresh/heat.csv"
PYTHONPATH=scripts python3 -B -c 'import sys,mixed_split_report as r; r.verify_poll(r.Path(sys.argv[1]))' "$fresh/poll.csv"
python3 -B scripts/mixed_split_run.py "$b" "$fresh"
python3 -B scripts/mixed_split_report.py "$fresh" "$fresh"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_split_plot.py "$fresh" "$fresh/comparison.png"
cat "$fresh/choice.txt" "$fresh/summary.csv"
```

[原始记录、采集环境、筛选及确认批](../evidence/mixed-split/) · [每批分位数](../evidence/mixed-split/summary.csv) · [七项离线测试](../tests/mixed_split_records.py) · [绘图脚本](../scripts/mixed_split_plot.py)
