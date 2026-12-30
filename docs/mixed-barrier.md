# 双线程到达和退出屏障的时间差怎样影响相邻进程？

**H77～H78 · 2026-12-27 · 实现 bda8605**　沿用[相邻进程等待追踪](mixed-wave.md)，固定 DRNR、每轴 256 个区间、96 步、4 个 MPI 进程各 2 个 OpenMP 线程。保持原始 CPU 绑定和 direct 的行分配、轮询与物理边界内核。实验选项 `direct-pair` 只改变步末两个线程确认完成的方式。

**主要发现**　两批原版共 192 次诊断，101 次出现三跳等待。每次只看第一处，24 次突出表现为退出时差，65 次为一个线程在该步内耗时较长，4 次为两线程都到了但尚未记录到首次退出，8 次缺少足够前序。退出时差值得处理，仍有其他慢轮来源。两版都各有 101/192 次诊断出现三跳等待，传播现象仍在。两批全程无追踪对照中，中位耗时分别降低 7.46%、10.59%，P90 分别上升 0.41%、降低 7.41%。

![首次三跳起点分型、独立计时与原版时间线](../evidence/mixed-barrier/comparison.png)

## 1　怎么辨认传播起点

[采样程序](../tools/mixed_hybrid_bench.cpp)在同一个 Linux 时间命名空间内用 CLOCK_MONOTONIC 读纳秒时钟。时间步从 1 编号。主线程负责 MPI，工作线程计算独立行。两线程各记进入该步、到达同步点前和离开后的时刻。主线程还记录投递、轮询、接收、切口行与等待发送的阶段。进程不在每步汇总，避免额外的全局同步。

令两线程的到达时间为 $a_p,a_w$，退出时间为 $l_p,l_w$，下标 $p$ 表示主线程、$w$ 表示工作线程。取工作线程减主线程，得到到达差 $A=a_w-a_p$ 和退出差 $X=l_w-l_p$。到齐至首次退出间隔 $C=\min(l_p,l_w)-\max(a_p,a_w)$。两线程从到达到退出所用时间之和严格等于

$$
(l_p-a_p)+(l_w-a_w)=|A|+2C+|X|.
$$

它衡量两个线程合计经历的等待。不能将各线程的等待相加当成墙钟时间。记录位置还包括计时指令和可能的调度间隙。

- **首次三跳。** 沿用[上一轮的保守判据](../scripts/mixed_wave_report.py)。设端点进程在第 $s$ 步的主线程开始时间为 $T$。沿相同方向的三个接收方在 $s,s+1,s+2$ 步均须至少比 $T$ 早 1 µs 开始等收，且第一次等待只归给最晚开始的邻居。时间顺序取本次求解第一个符合条件的步号。它是首次观测到三跳的位置，可能已经受更早、更短的等待影响。
- **只回看能影响发起通信的时间段。** 第 $s-1$ 步工作线程退出晚，主线程仍可先投递第 $s$ 步。要观察它是否拖慢当前投递，需要再往前查第 $s-2$ 步的退出差是否带到 $s-1$ 步的到达差。把 $s-1$ 步的 $A$ 分解成上一步的 $X$、两线程从上步退出到本步开始的间隔之差、两线程本步从开始到到达的用时之差。三个有符号数相加应精确等于 $A$。
- **分型方法。** [diagnose](../scripts/mixed_barrier_report.py) 对比 $s-1$ 步的 $|A|$、$C$、主线程晚退时长 $\max(0,-X)$ 和主线程退出到第 $s$ 步开始的间隔。最大项不足 10 µs 归为小差异。若 $|A|$ 最大，就取上述三项中沿晚到方向贡献最大的量。退出类包括前一步退出差延续和主线程直接晚退。早于第 3 步的起点不分类。规则只选一个最明显的时间特征，其余数值保留在每条记录中。
- **逐段参照。** 在同一批、同一模式、同一进程、同一时间步中，用其余 95 次诊断的分段中位数作对照。独立行阶段从投递完成计到等待接收前并扣除 MPI_Test 用时。这个墙钟区间可能包含调度暂停，不能直接当作 CPU 执行时间。两批常规最慢 10 次与诊断最慢 10 次，原版分别只重合 3 次、4 次。因此只对同一次诊断追溯时间线。

## 2　什么情况下会扩散

| 原版每批 96 次诊断 | 有三跳 | 主线程步内用时长 | 工作线程步内用时长 | 退出差 | 到齐后共同等待 | 缺前序 |
|---|---:|---:|---:|---:|---:|---:|
| [首轮](../evidence/mixed-barrier/first/starts.csv) | 51 | 23 | 14 | 11 | 1 | 2 |
| [复测](../evidence/mixed-barrier/repeat/starts.csv) | 50 | 14 | 14 | 13 | 3 | 6 |

- **退出差有两条路径。** 24 次中，17 次工作线程在 $s-2$ 步晚退并把时间差带入下一步，7 次主线程在 $s-1$ 步直接晚退。若把三跳门槛从 1 µs 提至 5 µs，90 次首发中仍有 21 次归入退出类。保持 1 µs，分型阈值改成 5 或 20 µs，退出类分别有 24、20 次。见[首轮阈值表](../evidence/mixed-barrier/first/cutoffs.csv)和[复测阈值表](../evidence/mixed-barrier/repeat/cutoffs.csv)。
- **主线程较慢的 37 次。** 最大额外用时落在独立行 18 次、等发送 7 次、等接收 6 次、切口行 4 次、投递与轮询各 1 次。工作线程较慢的 28 次中，它的步内用时均超过匹配中位数至少 10 µs。见[首轮分段](../evidence/mixed-barrier/first/phases.csv)和[复测分段](../evidence/mixed-barrier/repeat/phases.csv)。全体诊断中出现三跳不等于进入慢组。原版两批最慢的 20 次诊断中，17 次观察到三跳，其中只有 3 次首次三跳属于退出类。
- **容易被忽略的分母。** 每次求解从第 3 步起看两端，统计到首次三跳为止，无三跳的看到第 94 步。原版退出类共 128 个候选时点，其中 24 个对应首个三跳。工作线程用时长为 28/273，主线程用时长为 37/2940。两端、相邻时间步和同作业内观测都有关联，这些比例只作描述。见[首轮计数](../evidence/mixed-barrier/first/opportunities.csv)和[复测计数](../evidence/mixed-barrier/repeat/opportunities.csv)。

**实际样本。** [首轮作业 7 第 2 次](../evidence/mixed-barrier/example.csv)的 rank 3 在第 4 步主线程晚到 43.682 µs，晚退 2.223 µs。其独立行段耗时 49.845 µs，对照中位数 9.408 µs，等接收仅 1.212 µs。随后 rank 2、1、0 在第 5、6、7 步分别提前 33.462、24.575、20.478 µs 开始等收。图中选取原版诊断慢组里前序完整、最常见类别中首跳时间差最接近该类中位数的样本。

**主动扰动校验。** [专用测试程序](../tests/mixed_barrier_probe.hpp)对第 24 步的 rank 0 工作线程在到达前延迟 150 µs，再对第 64 步的 rank 3 工作线程在实际同步结束后、退出时间戳前延迟 150 µs。前者预期影响第 25 步，后者预期影响第 66 步。4 个作业两种实现共 16 处均识别正确，15 处形成预期三跳。[作业 4 第 2 次](../evidence/mixed-barrier/control/checks.csv)的第二处例外中，rank 2 的主线程比 rank 3 晚 691.349 µs 进入第 66 步，反过来让 rank 3 等待。单端晚退还需结合邻居的实际进度判断。人为延迟不编入常规基准。

## 3　只更换两线程的步末同步

本机 G++ 13.3 加载 Ubuntu libgomp1 14.2.0。上游 GCC 14.2.0 的 [libgomp 屏障实现](https://github.com/gcc-mirror/gcc/blob/releases/gcc-14.2.0/libgomp/config/linux/bar.c#L81-L128)和[等待路径](https://github.com/gcc-mirror/gcc/blob/releases/gcc-14.2.0/libgomp/config/linux/wait.h#L48-L68)给出一个可测试的机制。在无待处理任务时，最后到达者发布新一代的标记，然后执行唤醒操作。同伴可能已经观察到新标记并先行退出。`OMP_WAIT_POLICY=ACTIVE` 不能保证两个线程同时离开。上游源码用于理解机制，本次没有测量系统调用耗时。

实验版使用自写的 [PairGate](../src/mixed_hybrid.cpp)。每个线程有独立对齐的完成步号，初始为 0。第 $k$ 步完成所有读写后，以 `release` 发布 $k$，用 `acquire` 读取同伴步号，直到它至少达到 $k$。同伴可能已经进入下一步，等待相等会漏掉已越过的步号。两侧都需要这层保证，因为当前写入的缓冲将用于下一步读取，当前读取的缓冲也将被覆盖。主线程仍须先完成发送。参见 [C++ 原子内存序](https://eel.is/c++draft/atomics.order)。

只在多进程、每进程恰好两线程的 direct 时间步循环中启用。其他线程数按原 direct 处理，单进程继续走无通信路径。线程组建立、投影和结束同步仍用 OpenMP。该循环没有显式任务和取消点，不能用这种互报方法替换一般 OpenMP 屏障。两线程主动自旋，x86 使用 pause，适合专用 CPU，超额订阅或同核争用下有风险。未更改求解器默认配置。

| 每个模式每批 36,864 个进程时间步 | 首轮原版 → 双线程版 / µs | 复测原版 → 双线程版 / µs |
|---|---:|---:|
| 到达差绝对值中位数 | 4.810 → 3.917 | 4.849 → 3.937 |
| 到齐至首次退出中位数 | 0.332 → 0.180 | 0.341 → 0.181 |
| 退出差绝对值中位数 | 0.791 → 0.076 | 0.802 → 0.080 |
| 退出差绝对值 P99 | 2.183 → 0.275 | 2.223 → 0.281 |

[首轮](../evidence/mixed-barrier/first/barriers.csv)和[复测](../evidence/mixed-barrier/repeat/barriers.csv)中，原版平均每线程的同步时间中，来自到达差的部分分别约占 82.3% 和 82.0%。在双线程版中，退出类首次三跳由 24 次降至 16 次，但主线程步内用时长的类别由 37 次变为 50 次。两组独立运行，不能解读为同一事件改变了类别。即便实验版退出差的中位数很小，最大值仍达 544 和 552 µs。两批诊断慢组每次求解的接收等待中位数（按四个主线程取均值）分别为 1.005 → 0.975 ms、0.954 → 0.954 ms。

## 4　实际性能

| 批次 | 每版常规求解 | 推进中位数原版 → 双线程版 / ms | P90 原版 → 双线程版 / ms | 作业内中位数胜次 |
|---|---:|---:|---:|---:|
| [首轮](../evidence/mixed-barrier/first/summary.csv) | 96 | 1.881 → 1.741 (−7.43%) | 2.849 → 2.422 (−14.97%) | 31/48 |
| [复测](../evidence/mixed-barrier/repeat/summary.csv) | 96 | 1.825 → 1.624 (−11.04%) | 2.678 → 2.277 (−14.98%) | 32/48 |
| [全程无追踪](../evidence/mixed-barrier/plain/summary.csv) | 256 | 1.790 → 1.657 (−7.46%) | 2.732 → 2.743 (+0.41%) | 44/64 |
| [干净重建后全程无追踪](../evidence/mixed-barrier/confirm/summary.csv) | 256 | 2.002 → 1.790 (−10.59%) | 2.926 → 2.709 (−7.41%) | 44/64 |

前两批各 48 个独立 MPI 作业，每作业 ABBA 或 BAAB，A 为 direct，B 为 direct-pair。每四个作业交叉平衡实现顺序与诊断先后，表中仅使用常规推进时间。各版诊断相对各自常规时间的中位数变化为首轮 +4.44%、+4.63%，复测 +3.09%、+5.52%。第三批 64 个作业全程不采样，每作业 ABBA BAAB 或取反。鉴于这批 P90 没有延续前两批的下降，追加第四批，使用干净重建的同一版本和同一方案，基准可执行文件逐字节一致。图中保留追加前的三批，表中分列全部结果。

**不确定性。** 按完整作业配对重采样 2000 次，保留作业内相关性。第三批中位耗时相对变化的 95% 区间为 −14.75% 至 −0.013%，P90 为 −10.63% 至 +10.69%。第四批相应区间为 −14.98% 至 −4.84%、−15.42% 至 +1.22%。两批无追踪对照均支持本机中位耗时改善，P90 变化方向不一，两个区间均含 0。保留原版 direct，双线程版供独占核心且以中位吞吐为主要目标的场景试用。

[采集环境](../evidence/mixed-barrier/first/environment.txt)为 Ryzen 9 8945HX、WSL2 Ubuntu 24.04、Open MPI 4.1.6、Release C++17、`-O3 -DNDEBUG -ffp-contract=off`，项目 SIMD 选项关闭。CPU 顺序固定为 0、2、4、6、8、10、12、14，每两个依次放置一个进程的主线程和工作线程。启动前观察 0.4 s，要求八个 CPU 平均忙占比 ≤5%、单核 ≤25%。每次先预热 8 步，重新分发相同初值，取 4 个进程推进墙钟时间的最大值，排除分发、回收、独立验证。P90 用 $0.9(n-1)$ 位置线性插值，未剔除慢样本。单机结论不外推到多节点或其他 OpenMP 运行库。

## 5　数值核验与复现

> `git archive bda8605` 的旧版本重建需要原开发历史。当前快照可直接回放存档，详见[复现范围](evidence.md#snapshot-scope)。

[验证日志](../evidence/mixed-barrier/validation.log) · [热量表](../evidence/mixed-barrier/heat.csv) · [C++ 单步与连续推进](../tests/mixed_progress_heat.cpp) · [离线测试](../tests/mixed_barrier_records.py)

- 先验证串行解析解收敛表、旋转对照与逐步热量，再计时。两版与同一份参考表逐字节相符。四种进程线程组合的旋转误差最大约 3.55×10⁻¹⁵。固定原绑定下，两版对每轴 256、1024 区间和 DRNR、RNDR 各验 96 步，共 768 个热量步。目标算例的单步及累计残差最大约 7.29×10⁻¹⁶、9.71×10⁻¹⁶。热量按新旧层能量之差加上旧层净外流乘时间步核算，包含角点权重与恒温边反力。
- 在原有逐步回收之外，另从相同初值分别无追踪地连续推进 1 到 96 步，核对每次最后两层，检查完成步号复用和奇偶交换。额外回收只在验证程序中做。224 个正式作业中，1,408 次常规推进和 384 次诊断的第 95、96 步逐点对照串行，最大差为 0。人工延迟另列。
- 6 种组合、12 种实现选项、81 种边界排列和额外轮询间隔共检查 138,240 对双层场，最大差 0。43,200 个全域热量步最大单步、累计残差约 5.14×10⁻¹⁵、2.39×10⁻¹⁴，3,636 个非空名义子域最大残差约 3.09×10⁻¹⁵。新同步路径在 3×2 和 4×2 两种组合实际生效，其余组合检查回退。双层差上限 10⁻¹²，单步和子域残差须 <10⁻¹²，累计 <10⁻¹¹。
- 严格 Release 154/154。补充分段检查后单独复跑记录测试通过，干净快照 bda8605 重新构建混合边界 51/51，回放 26 张原始统计表和图逐字节相同。SIMD Release、ASan + UBSan Debug 各通过 5 项定向测试，另跑时间线与无追踪入口。未做 ThreadSanitizer 或宿主机调度追踪。

在 WSL Ubuntu 24.04 项目根目录用 Bash 运行。依赖 CMake、Ninja、G++、MPI、OpenMP、Python ≥3.10，画图使用安装 Matplotlib 和中文字体的环境。第一段回放已存档数据，最后一项单独回放追加的无追踪作业。跨版本的字体和 Matplotlib 可能产生不同的 PNG 字节。

```bash
set -e
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 5
ctest --test-dir "$b" -R '^mixed_' --no-tests=error --output-on-failure -j 12
python3 -B tests/mixed_barrier_records.py -v
d=evidence/mixed-barrier
out="$b/replay-barrier"
python3 -B scripts/mixed_barrier_report.py "$d" "$out"
for p in first repeat; do
  for t in summary solves windows groups links sensitivity starts cutoffs opportunities barriers phases; do
    cmp "$d/$p/$t.csv" "$out/$p/$t.csv"
  done
done
for f in example.csv example_info.csv control/checks.csv plain/summary.csv; do cmp "$d/$f" "$out/$f"; done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_barrier_plot.py "$out" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
PYTHONPATH=scripts python3 -B - "$d/confirm" "$out/confirm" <<'PY'
from pathlib import Path
from sys import argv
from mixed_wave_report import untraced
untraced(Path(argv[1]), Path(argv[2]), barrier=True)
PY
cmp "$d/confirm/summary.csv" "$out/confirm/summary.csv"
```

实际采集需原机 CPU 编号及独占的测试时段。若使用其他机器，先检查逻辑 CPU 和核心映射。新目录保留本次采集，避免覆盖原始数据。统计与样本选择在[分析脚本](../scripts/mixed_barrier_report.py)，顺序和负载检查见[作业脚本](../scripts/mixed_wave_run.py)。

```bash
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=ACTIVE
for mode in direct direct-pair;do
 mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" --poll-rows 16 verify > "$b/eigen.csv"
 cmp evidence/mixed/convergence.csv "$b/eigen.csv"
 mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$mode" --cpus 0 2 4 6 8 10 12 14 >"$b/heat.csv"
 cmp evidence/mixed-barrier/heat.csv "$b/heat.csv"
 echo "Matched heat and eigen $mode"
done
dst=$(mktemp -d "$b/barrier.XXXXXX")
for phase in control first repeat plain; do
  opts=()
  if [[ "$phase" != first ]]; then opts=("--$phase"); fi
  python3 -B scripts/mixed_wave_run.py "$b" "$dst/$phase" --barrier "${opts[@]}"
done
python3 -B scripts/mixed_barrier_report.py "$dst" "$dst"
if [[ -f "$dst/example.csv" ]]; then
  OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_barrier_plot.py "$dst" "$dst/comparison.png"
fi
# 单独重建同一版基准后再测一次。等其他测试结束后采集。
fresh=$(mktemp -d "$b/fresh.XXXXXX")
git archive bda8605 | tar -x -C "$fresh"
cmake -S "$fresh" -B "$fresh/build" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$fresh/build" -j 5 --target mixed_hybrid_bench
python3 -B "$fresh/scripts/mixed_wave_run.py" "$fresh/build" "$dst/confirm" --barrier --plain
PYTHONPATH=scripts python3 -B - "$dst/confirm" "$dst/confirm" <<'PY'
from pathlib import Path
from sys import argv
from mixed_wave_report import untraced
untraced(Path(argv[1]), Path(argv[2]), barrier=True)
PY
```

**后续验证**　[独立行计算的线程 CPU 时间与调度事件](mixed-cpu.md)给出了分段证据、采样开销及无采样向量化对照。两次实验的事件不逐条对应，WSL 无法直接观察到的宿主机调度仍单列为未知。
