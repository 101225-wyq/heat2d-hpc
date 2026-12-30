# 小网格 DRNR 的慢轮会跟着 CPU 移动吗？

**H73～H74 · 2026-12-27 · 实现 bf903ad**　交换八个执行位置后，rank 3 的线程 1 仍经常累计计算最久，但这种现象在快组更常见。慢轮同时伴随计算、接收和步末屏障用时上升。没有稳定证据能将它们归给 CPU 14、某个进程编号或某一类线程。

**保留原绑定。** 进程反序是值得保留的实验选项。三次 DRNR 对照的 P90 都下降，只有最后一次中位数也下降。单独把首末两个工作线程换位，两个指标都退步。求解器、默认通信模式、每步轮询策略和线程行分工保持原样。

![前两轮八种绑定的常规耗时和诊断慢轮分布](../evidence/mixed-pin/comparison.png)

后续恢复原绑定，用[分时间段的通信与计算追踪](mixed-wave.md)检查同一次求解里慢轮怎样沿相邻进程传播。

## 绑定策略的实际收益

表中为无逐步计时的 96 步推进时间，单位 ms。括号中变化用未舍入的统计量计算。每个区组中，每种绑定独立启动一个作业，比较同组作业内 6 次 DRNR 的中位数，得到最后一列的胜次。

| 批次 | 绑定调整 | 中位数，原始 → 调整 | P90，原始 → 调整 | 作业胜次 |
|---|---|---:|---:|---:|
| 首轮 | 6 进程反序 | 1.860 → 1.867 (+0.39%) | 2.978 → 2.588 (−13.08%) | 9/16 |
| 复测 | 6 进程反序 | 2.240 → 2.280 (+1.80%) | 4.807 → 3.685 (−23.33%) | 8/16 |
| 定向 | 6 进程反序 | 2.192 → 2.064 (−5.86%) | 3.296 → 3.106 (−5.77%) | 10/24 |
| 定向 | 8 只交换 rank 0、3 | 2.192 → 2.297 (+4.77%) | 3.296 → 3.389 (+2.81%) | 9/24 |
| 定向 | 9 只交换 rank 0、3 的线程 1 | 2.192 → 2.371 (+8.16%) | 3.296 → 3.403 (+3.23%) | 11/24 |

- **为什么只看一轮容易误判**　首轮按两项指标中改善较小的一项选出编号 6。只在每个进程内交换线程的编号 1，首轮中位数与 P90 分别升 10.64%、14.66%，复测却降 8.28%、27.69%。复测的所有新绑定都比当轮基线 P90 低。查[首轮逐次记录](../evidence/mixed-pin/first/traces.csv)，原绑定常规最慢 10 次有 6 次来自同一作业 15。[复测](../evidence/mixed-pin/repeat/traces.csv)有 8 次来自作业 55 和 57。慢轮在作业内成群，同一作业内重复 6 次不能当作 6 次独立启动。
- **为什么还保留原绑定**　[定向对照](../evidence/mixed-pin/focus/effects.csv)中，逐个删除区组后，编号 6 的中位数变化在 −9.67% 至 −0.88% 之间，P90 在 −10.22% 至 +0.56% 之间。三批对照的整组 Bootstrap 区间对这两个指标均跨过 0。定向对照中，全部样本混合后的中位数下降，同时多数作业的中位数没有赢，两者统计对象不同。同期诊断 MPI 用时中位数还从 1.012 增至 1.046 ms。RNDR 的 P90 三次分别变化 −8.43%、+15.29%、+3.42%，无法跨布局推广。
- 全部方案见[首轮汇总](../evidence/mixed-pin/first/summary.csv)、[复测汇总](../evidence/mixed-pin/repeat/summary.csv)和[定向汇总](../evidence/mixed-pin/focus/summary.csv)。首轮选择只用于提出候选，后两批是新作业。没有剔除慢作业。

## 怎样区分 CPU、进程与线程角色

下表每列统计在一次诊断求解中累计计算用时最长的线程，前两轮各 8 种绑定。快组每种取 48 次，慢组每种取 10 次。统计量为次数，各行有重叠。

| 条件 | 首轮快组 /384 | 首轮慢组 /80 | 复测快组 /384 | 复测慢组 /80 |
|---|---:|---:|---:|---:|
| CPU 14 | 55 | 8 | 51 | 25 |
| rank 0 或 3 | 336 | 56 | 308 | 54 |
| rank 3 | 280 | 33 | 220 | 27 |
| 主线程 0 | 70 | 46 | 119 | 47 |
| 工作线程 1 | 314 | 34 | 265 | 33 |
| rank 3 的线程 1 | 271 | 20 | 198 | 16 |

1. **CPU 信号会漂移。** 首轮慢组最多的是 CPU 2（16/80），复测是 CPU 14（25/80）。在后者的 25 次中，仅 2 次同时是 rank 3 的线程 1，其余 23 次分散在其他身份。定向对照中 CPU 14 和 CPU 2 各 10/60 次，且该批没有遍历全部组合。CPU 14 在复测有异常集中的表现，尚未稳定重现。
2. **稳定出现的是某个分区的计算偏慢。** 跨所有诊断，rank 3 的线程 1 每行计算用时相对同次线程中位数的比值中位数为 1.188、1.185，定向对照为 1.180。它负责上壁 Robin 边界及邻近行。快组中它计算最久的占比分别为 70.6%、51.6%，慢组中降到 25%、20%。单看慢组命中次数会误判。该线程在定向对照从 CPU 14 移到 CPU 2 后，编号 9 下慢组命中从 6/15 降到 4/15，常规耗时反而增加。进程号仍和物理行、边界类型、邻居数绑定，不能独立确定是编号本身还是分区任务。
3. **主线程在慢组更常成为计算最慢者。** 两轮分别有 46、47 次。按各自每步实际更新行数归一化后变为 38、43 次，接近两种角色各半。进程 0 到 3 的主线程各算 34、33、33、32 行，工作线程各算 31、31、31、32 行。主线程还负责进度检查和切口行，普通内部行与物理边界行成本有差异。当前对照没有交换线程的算法职责。详见[首轮分组](../evidence/mixed-pin/first/factors.csv)、[复测分组](../evidence/mixed-pin/repeat/factors.csv)与[定向线程明细](../evidence/mixed-pin/focus/cells.csv)。

## 慢轮里同时变长的阶段

按诊断推进时间分组后各取中位数，单位 ms。接收与发送取四个主线程平均剩余等待，步末屏障取八线程平均，计算取线程最大累计值。各阶段可能重叠，不可直接相加。MPI 用时在单个进程内先累加投递、检测与等待，再取进程最大值。

| 批次 | 分组 | 诊断推进 | 最长计算 | 接收等待 | 剩余发送 | 步末屏障 |
|---|---|---:|---:|---:|---:|---:|
| 首轮 | 快 384 | 1.664 | 1.177 | 0.181 | 0.061 | 0.366 |
| 首轮 | 慢 80 | 3.790 | 2.298 | 1.354 | 0.299 | 1.318 |
| 复测 | 快 384 | 1.881 | 1.268 | 0.280 | 0.082 | 0.461 |
| 复测 | 慢 80 | 4.471 | 2.590 | 1.711 | 0.377 | 1.653 |
| 定向 | 快 288 | 1.761 | 1.195 | 0.246 | 0.063 | 0.426 |
| 定向 | 慢 60 | 3.938 | 2.286 | 1.377 | 0.287 | 1.422 |

三批慢组分别只有 1/80、2/80、2/60 次记录到 Linux 线程非自愿切换。常规与诊断最慢组按相同作业、相同槽位对应，重合 39/80、32/80、26/60。接收等待包含邻居晚到等影响，整轮累计指标也没有记录每一步谁先变慢。下一步宜固定绑定，按短窗口采集相邻进程的计算、投递、接收完成与到达屏障时刻，配无采样对照，检查等待怎样传播。

## 固定了什么，怎样换位

固定 [direct 求解器](../src/mixed_hybrid.cpp)、每 16 行检查接收进展、4 个 MPI 进程和每进程 2 个 OpenMP 线程。每轴 256 个区间，257×257 个物理节点，连续 96 步。单位正方形，扩散率与导热系数均为 1，时间步长为 $1/(8N^2)$。初温为 $20+40\sin(\pi x)\sin(\pi y)$。按左、右、下、上排列，DRNR 分别用恒温 20、对流系数 2 环境 0、外法向温度梯度 4、对流系数 2 环境 10。旋转后的 RNDR 只做交叉核对。[边界参数与初值](../tools/mixed_cases.hpp)和[上轮等待实验](mixed-tail.md)可供对照。

[启动脚本](../scripts/mixed_pin_run.py)按 rank 0 到 3 排列 CPU，每个进程先列主线程 0，再列工作线程 1。把八个位置编号为 $i=2r+t$。编号 0～7 对位置执行按位异或 `i ^ mask`。高两位只交换进程占用的整对 CPU，最低位只交换各进程内部的两个线程。八种绑定各跑一遍，每个线程恰好在每个 CPU 上出现一次。编号 8、9 是后续单独检验首末分区的对照。

| 编号 | rank 0 | rank 1 | rank 2 | rank 3 | 控制变量 |
|---:|---|---|---|---|---|
| 0 | 0,2 | 4,6 | 8,10 | 12,14 | 原始绑定 |
| 1 | 2,0 | 6,4 | 10,8 | 14,12 | 每个进程内交换线程 |
| 2 | 4,6 | 0,2 | 12,14 | 8,10 | 0 ↔ 1、2 ↔ 3 |
| 3 | 6,4 | 2,0 | 14,12 | 10,8 | 2 加线程交换 |
| 4 | 8,10 | 12,14 | 0,2 | 4,6 | 0 ↔ 2、1 ↔ 3 |
| 5 | 10,8 | 14,12 | 2,0 | 6,4 | 4 加线程交换 |
| 6 | 12,14 | 8,10 | 4,6 | 0,2 | 0 ↔ 3、1 ↔ 2 |
| 7 | 14,12 | 10,8 | 6,4 | 2,0 | 6 加线程交换 |
| 8 | 12,14 | 4,6 | 8,10 | 0,2 | 只换首末进程 |
| 9 | 0,14 | 4,6 | 8,10 | 12,2 | 只换首末进程的线程 1 |

[绑定检查](../tools/mixed_placement.hpp)与[逐步热量核验](../tests/mixed_progress_heat.cpp)共用同一套顺序。用 `mpirun --bind-to none` 和 `OMP_PROC_BIND=FALSE` 让工具显式设置每个线程的单 CPU 掩码。启动时、两次试验各自开始前、全部结束后检查线程数、`sched_getaffinity` 与 `sched_getcpu`。热量工具每个算例后也复查。计时循环中没有重新绑定。固定线程数，禁用动态缩减，等待策略为 ACTIVE。

[本机环境](../evidence/mixed-pin/first/environment.txt)为 Ryzen 9 8945HX、WSL2 Ubuntu 24.04、Open MPI 4.1.6、G++ 13.3、C++17 Release，`-O3 -DNDEBUG -ffp-contract=off`，项目 SIMD 关闭。八个 CPU 在 WSL 报告的八个不同核心上，CPU 14 的同核列表是 14–15。对照同版 [WSL2 内核设置亲和性](https://github.com/microsoft/WSL2-Linux-Kernel/blob/linux-msft-wsl-6.18.33.2/kernel/sched/syscalls.c#L1147-L1164)、[同核列表](https://github.com/microsoft/WSL2-Linux-Kernel/blob/linux-msft-wsl-6.18.33.2/drivers/base/topology.c#L80-L86)和 [Hyper-V 调度机制](https://learn.microsoft.com/en-us/windows-server/virtualization/hyper-v/manage/manage-hyper-v-scheduler-types)，读数只能定位到来宾 CPU。没有采到宿主调度轨迹，无法确认某个固定物理核心或一次具体的宿主迁移。上游仅作阅读，未复制或重编。

## 怎样读原始记录

- [首轮](../evidence/mixed-pin/first)与[复测](../evidence/mixed-pin/repeat)各 16 个配对区组，每组包含 8 个独立 MPI 作业。每种绑定在每个顺位各出现两次，一次先诊断、一次后诊断。组内每种有序相邻组合出现两次。复测改变顺序。首轮在 7 个新绑定中，按中位数与 P90 相对变化百分比的较大者从小到大选一个复测对象，同分选小编号。复测仍保留全部方案。结果只与同轮编号 0 相比。
- [定向对照](../evidence/mixed-pin/focus)使用 24 个配对区组，每组 4 个独立作业。锁定 0、6、8、9，每种方案在每个顺位和诊断先后组合各出现三次。每个作业启动前采样 0.4 秒，要求所选 CPU 的平均忙占比 ≤5%、单个 CPU 最高 ≤25%，最多尝试 30 次。保留所有启动后的样本。作业前的空闲检查无法保证运行时一直空闲。
- 每个作业绑定一次，先 6 次 DRNR，再 2 次 RNDR。每次独立初始化、预热 8 步，再各从相同初温开始一次常规和一次诊断求解。[常规耗时](../tools/mixed_hybrid_bench.cpp)用各进程推进时间的最大值，含投影、建队、计算、通信、同步，排除初值分发、汇集、串行核验和启动。另存含分发与回收的 `total_s`。RNDR 总是后跑，不能把跨布局差异完全归因于边界。
- [统计脚本](../scripts/mixed_pin_report.py)中 `records.csv` 的 `block` 是全轮作业号，`slot` 是作业内第几次。第 $i$ 条记录对应 `workers.csv` 顺序中的第 $8i$ 到 $8i+7$ 条（从 0 起）。`traces.csv` 将作业号标为 `job`，另给配对区组 `pair`、组内顺位 `position` 与绑定 `mask`。P90 在排序后从 0 起的 $0.9(n-1)$ 处线性插值。配对胜次比较同组两个作业各自的中位数。每次删掉一个完整区组重算，并用固定种子 73 有放回抽取整组 2000 次，取变化的 2.5% 和 97.5% 分位。区间只描述当前批次敏感性，未修正多重筛选和时间相关性。
- 按每个布局和绑定的诊断耗时单独分组，快组取最低一半，慢组取最高 10% 向上取整。每次诊断标出累计计算最长者，并另按实际行数复算。并列时取进程号、线程号最小者。`cells.csv` 保留每个线程在每个绑定下的记录。`factors.csv` 按 CPU、进程、线程角色、线程身份汇总命中次数、涉及的独立作业数，以及每行耗时相对同次 8 线程中位数的比值中位数。每行量用计算墙钟除以 96 和每步实际独立行加切口行之和，未扣除物理边界与内部行的计算差异。

## 验证与复现

[验证日志](../evidence/mixed-pin/validation.log) · [逐步热量结果](../evidence/mixed-pin/heat.csv) · [原始记录和统计回归](../tests/mixed_pin_records.py)

- 352 个独立 MPI 作业，每次常规和诊断均核对第 95、96 步。共 2816 次常规和 2816 次诊断，其中 DRNR 4224 次、RNDR 1408 次。与串行的双层场最大绝对差均为 0。前置 4×2 回归的 direct 覆盖 81 种边型，1908 对双层场最大差 0，另验 16 对轮询间隔。串行解析解收敛表逐字节相符，4 种进程线程组合的旋转最大差约 $3.55\times10^{-15}$。
- 对 10 种绑定逐一回收每步双层场。每种 256 与 1024 区间各两种边界，分别使用间隔 16 和 1。合计 3840 步，1024 只作核验。按旧层净向外热流检验 $E^{m+1}-E^m+\Delta t P^m_{out}$ 和从初值起的累计收支，含角点权重和恒温反力。目标 DRNR 的 960 步双层差为 0，最大单步、累计残差为 $7.29\times10^{-16}$、$9.71\times10^{-16}$。全矩阵双层差为 0，最大残差分别为 $3.83\times10^{-15}$、$3.55\times10^{-15}$。验收限值为双层差 ≤10⁻¹²，单步残差 <10⁻¹²，累计残差 <10⁻¹¹。逐步回收不计入性能结果。
- 严格 Release 全套 148 项通过。由 bf903ad 干净快照重建后 45 项混合边界测试通过。15 张统计表和对照图逐字节重建成功。
- 重复 CPU、负编号和参数不足实际被拒绝。独立用原始记录复算分位数、整组胜次、最长计算与按行归一化后的命中数。篡改 CPU、槽位和上一层误差均被测试检出。额外的 SIMD Release 与 ASan + UBSan Debug 各跑 4 项针对性测试和绑定 9 的工具检查，关闭泄漏检查，未运行 ThreadSanitizer。

在 Linux 仓库根目录用 Bash，依赖与[前一轮](mixed-tail.md)相同。优先离线复算。以下 `cmp` 用于相同工具链，跨平台时以数值阈值和统计定义为准。

```bash
set -e
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 4
ctest --test-dir "$b" -R '^mixed_' --no-tests=error --output-on-failure -j 12
d=evidence/mixed-pin
out="$b/replay-pin"
for phase in first repeat focus; do
  opts=()
  if [[ "$phase" != first ]]; then opts=("--$phase"); fi
  python3 -B scripts/mixed_pin_report.py "$d/$phase" "$out/$phase" "${opts[@]}"
  for table in summary cells traces effects factors; do
    cmp "$d/$phase/$table.csv" "$out/$phase/$table.csv"
  done
done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_pin_plot.py \
  "$out/first" "$out/repeat" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
echo "Matched 15 CSVs and figure"
```

重新计时前，用 `lscpu -e=CPU,CORE` 确认八个 CPU 可用、分属不同核心。在本机按以下命令验证全部绑定。其他机器需将 CPU 编号按同一种映射替换，并在启动和重算命令中传入相同的 `--cpus`。

```bash
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE OMP_WAIT_POLICY=ACTIVE
mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange direct --poll-rows 16 verify > "$b/eigen.csv"
cmp evidence/mixed/convergence.csv "$b/eigen.csv"
for m in {0..9}; do
  c=()
  for i in {0..7}; do c+=($((2*(i^m)))); done
  if [[ $m = 8 ]]; then c=(12 14 4 6 8 10 0 2); fi
  if [[ $m = 9 ]]; then c=(0 14 4 6 8 10 12 2); fi
  mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 direct --cpus "${c[@]}" > "$b/heat-$m.csv"
  cmp evidence/mixed-pin/heat.csv "$b/heat-$m.csv"
done
```

先关闭其他计算作业，再运行以下命令。重测结果写入独立目录。复算存档时应得到同一候选，换机器重测时首轮候选可能变化。`--focus` 只复现实验中锁定的编号，未对新机器自动调优。

```bash
dst=$(mktemp -d "$b/pin.XXXXXX")
for phase in first repeat focus; do
  opts=()
  if [[ "$phase" != first ]]; then opts=("--$phase"); fi
  python3 -B scripts/mixed_pin_run.py "$b" "$dst/$phase" "${opts[@]}"
  python3 -B scripts/mixed_pin_report.py "$dst/$phase" "$dst/$phase" "${opts[@]}"
done
```
