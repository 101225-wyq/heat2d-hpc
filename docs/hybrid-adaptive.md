# Heat2D 自适应负载均衡与调度选择

本页保留 V1 数据。当前 `--schedule adaptive` 运行 [V3.4](hybrid-rounds.md)，`--schedule adaptive-v3.3` 复测 [V3.3](hybrid-tail.md)，`--schedule adaptive-v3.2` 运行 [V3.2](hybrid-stability.md)，`--schedule adaptive-v3.1` 运行 [V3.1](hybrid-budget.md)，`--schedule adaptive-v2` 运行 [V2](hybrid-selection.md)。V1 采集脚本和存档 CSV 沿用旧标签 `adaptive`。当前 adaptive_fields 已扩展到六个调度路径，历史 376 次为其中的 V1 部分。

**结论**　保留 `baseline` 为默认值，`--schedule adaptive-v1` 作为可选策略。WSL2 上实际触发自适应的 6 个配置各测两批。计入选择成本后，自适应在 96 对同轮比较中快于默认版 73 次，快于固定 `combined` 34 次。遇到固定重复的算例，仍值得先与手动选定的高性能策略比较。

[策略计算](../src/adaptive_policy.hpp) · [混合推进](../src/mpi_hybrid.hpp) · [测试记录](../evidence/hybrid-adaptive/validation.log) · [上轮固定分工](hybrid-balance.md)

![自适应整次推进的加速比和各策略使用的时间步占比](../evidence/hybrid-adaptive/adaptive.png)

左图每点取同一批 8 个配对耗时比的中位数，比值大于 1 表示自适应更快。右图按时间步数统计，每个时间步跨所有进程只计一次。浅灰色的选择阶段同样推进真实温度场，颜色宽度不能解释为耗时占比。

## 实测对照

P×T 表示 MPI 进程数 × 每个进程的 OpenMP 线程数。每格按 A / B 排列，各策略列是整段推进的中位耗时，单位 ms。末列是同轮 `baseline / adaptive` 比值的中位数，括号内为该批自适应赢得的轮数，共 8 轮。各列时间取自[汇总](../evidence/hybrid-adaptive/summary.csv)，末列取自[配对对照](../evidence/hybrid-adaptive/effects.csv)。

| 内点 | 步数 | P×T | baseline | overlap | combined | adaptive | 配对比（胜出） |
|---|---:|---:|---:|---:|---:|---:|---:|
| 256² | 512 | 4×2 | 9.09 / 11.30 | 8.16 / 10.85 | 8.06 / 9.98 | 8.38 / 10.37 | 1.158（7） / 1.098（6） |
| 1024² | 192 | 4×2 | 48.31 / 49.31 | 48.10 / 48.56 | 44.58 / 47.78 | 46.92 / 48.90 | 1.073（6） / 1.026（6） |
| 1024² | 768 | 4×2 | 196.69 / 196.22 | 190.38 / 239.95 | 179.70 / 193.22 | 185.52 / 196.32 | 1.063（6） / 1.025（6） |
| 2048² | 48 | 4×2 | 69.67 / 69.11 | 71.14 / 71.55 | 67.07 / 78.88 | 70.96 / 81.83 | 1.000（4） / 0.945（2） |
| 2048² | 96 | 4×2 | 160.69 / 155.27 | 138.21 / 139.76 | 135.54 / 153.26 | 147.84 / 154.86 | 1.051（6） / 0.998（4） |
| 1024² | 192 | 2×4 | 47.24 / 46.89 | 46.14 / 43.84 | 43.15 / 43.28 | 45.62 / 45.65 | 1.040（7） / 1.024（5） |
| 769×515 | 257 | 3×2 | 32.78 / 33.40 | 34.70 / 32.06 | 32.98 / 31.43 | 32.20 / 30.60 | 1.059（6） / 1.098（8） |
| 1024×256 | 192 | 1×2 | 43.05 / 47.01 | 41.09 / 44.38 | 43.03 / 44.83 | 43.47 / 45.45 | 0.996（4） / 0.978（3） |
### 哪些配置值得用

- **小工作集**　256²、4×2 共 512 步，相对默认版中位耗时减少 7.84% 和 8.24%。固定组合版仍快约 4%。自适应选择有成本，也未必能挑中最好的分工。
- **非整除分区**　769×515、3×2 是本轮新增的矩形算例。自动版相对默认版减少 1.75% 和 8.40%，相对固定组合版减少 2.36% 和 2.66%。这是唯一一个在两批中位耗时上均胜过全部 3 种固定对照的配置。相对组合版仅赢了 4/8、6/8，证据仍有限。
- **重新选择的长算例**　1024²、4×2、768 步时，A 批相对默认版减少 5.68%，B 批增加 0.05%。B 批同轮配对仍赢了 6/8，配对中位比为 1.025。两种统计的分组方式不同。16 次求解有 14 次第二段改选了不同策略，说明规则会响应运行时变化。短窗口也可能把抖动当成趋势，尚无证据证明每次切换都必要。
- **大工作集与短算例**　2048²、4×2、96 步的两批中，固定 overlap 均快于自动版。若只有 48 步则直接走 baseline，不执行通信探测。此时 B 批两列仍为 69.11 和 81.83 ms。两组是独立计时，运行环境和顺序波动足以影响结论。1×2 也会直接回退。这两组均未计入上面 96 对实际选择的统计。
- **最强对照**　在启用策略选择的 12 个配置批次中，自适应的中位耗时有 11 组低于 baseline、7 组低于 overlap、2 组低于 combined。固定 combined 使用 1/16 减负并交替扫行。本轮候选只用现场估算的移交量，未穷举固定权重。试跑、重复建立线程组、全局归约和未选到合适的分工都可能拉低收益。现有测量不能给每一项分摊耗时。

## 如何根据工作集和通信时间决策

入口是 `heat2d_hybrid --threads T --schedule adaptive-v1`。由启动参数固定 P、T 和各进程边界。动态调整发生在每个进程内部，线程分行可因本地负载而不同。进程之间不迁移网格，不更改物理时间步。

1. **筛掉无法摊薄采样成本的情况。** 少于 64 步、只有一个进程或一个线程、最小分区不足 4T 行时直接用 baseline。其余情况每 512 步重新选择，尾段不足 64 步时并入上一段。768 步因此分为 512 与 256 步。所有进程均从相同的全局行分区表计算最大和最小分区，避免余数行引起通信顺序不一致。
2. **估算行归属。** 每段以均分 overlap 推进 2 步，再对接下来 4 步计时。记本进程行数 n，主线程初始行数 q = ceil(n/T)，其余线程最多各有 w = ceil((n−q)/(T−1)) 行。M 是主线程两次 MPI_Sendrecv 在 4 步中的累计调用时间，P₀ 是该线程计算时间，W 是其他线程中最大累计计算时间。M 含邻居到达偏差。步末等待不再计入。
3. **换算为行数。** 预估移交 d 行后，主线程时间为 `M + P₀ − d·P₀/q`，最慢工作线程时间约为 `W + d·W/[w·(T−1)]`。两式相等给出下面的估计。这里假设局部每行代价近似恒定，新增工作能均摊给其他线程。最慢工作线程可能并非行数最多者，估计需要后续实测确认。

```text
excess = M + P₀ − W
cost   = P₀ / q + W / (w × (T − 1))
d      = round(min(floor(q / 4), excess / cost))
```

若 excess 不超过主线程总时间的 5%，或样本无效，则 d 取 0。主线程保留首末行及 q−d−2 个内行，其余连续分给工作线程，余数优先。每个内点仍只读旧层并写新层。两端只有主线程读取接收的幽灵行。分段之间保留当前场和上一层，奇数步时同步 Field 的缓冲区归属。

4. **限定候选。** ID 0 为 baseline，ID 1 为均分 overlap。任一进程提出正移交量时加入 ID 2，即按各进程 d 移交的 overlap。用最大分区估算双层字节数 `16 × (nx+2) × ceil(max_rows/T)`。只在大于 1 MiB 且不超过 4 MiB 时尝试 ID 3，即在本地 d 上交替扫行。上轮大网格出现未命中增加，因此先用该工作集区间筛选。这是本机实验参数，不代表某一级缓存的精确容量或通用阈值。
5. **实测选取。** 每个候选跑 3 个有效窗口，各轮循环移位。一般窗口宽度取 `clamp(floor(段长/96), 1, 5)`。有交替扫行候选时，所有候选都用 `2 × max(1, floor(段长/192))` 步以覆盖正反两向。每个窗口由 `MPI_Allreduce(MPI_MAX)` 取最慢进程时间。取各候选的三个窗口中位数，最快者比 baseline 节省超过 3% 才替换它。平局按较小 ID 优先。所有进程执行相同的候选序列和归约。3 轮无法在有 4 个候选时完全平衡位置，评分仅用于决策。

### 现场决策能否复核

[逐进程记录](../evidence/hybrid-adaptive/decisions.csv)保留了实测 M、P₀、W、建议移交量、按候选汇总的窗口中位秒数与最终策略。每段选择阶段为 `6 + 3 × 候选数 × 窗口宽度` 个真实时间步。后续只推进剩余步数，未重复计算或回滚。

例如 A 批 1024²、4×2、192 步第 1 轮，各进程分别建议移交 32、32、32、14 行。4 种策略的窗口中位耗时约为 484.74、473.07、471.89、482.11 µs。ID 2 仅比默认版快约 2.65%，没有达到 3% 门槛，所以前 30 步后，余下 162 步仍用默认版。

[离线脚本](../scripts/adaptive_report.py)独立检查 112 个有效选择段。22 段保留 baseline，18 段用均分 overlap，37 段用动态移交，35 段用移交加交替扫行。400 条有效进程探测中有 120 条达到移交上限，234 条在尾段实际使用了非零移交量。保持两类线程实测计算时间不变，仅在公式内令 M 为零，342 条建议值随之变化。这是模型敏感性检查，未模拟真实移除通信后的执行时间。

参考了分子动力学求解器 [LAMMPS 的周期与阈值判断](https://github.com/lammps/lammps/blob/c7ae612a9497437412cb787b78769570f48653dd/src/fix_balance.cpp#L229-L261)及[按计算时间建权重的实现](https://github.com/lammps/lammps/blob/c7ae612a9497437412cb787b78769570f48653dd/src/imbalance_time.cpp#L55-L80)。Heat2D 单独记录通信时间并保持 MPI 子域不变。未复制或运行上游代码。

## 验证与复现

[实测环境](../evidence/hybrid-adaptive/environment.txt)为 WSL2 Ubuntu 24.04、Ryzen 9 8945HX、Windows Balanced、GCC 13.3 与 Open MPI 4.1.6。Release 使用 `-O3 -ffp-contract=off`。正式计时关闭可选 SIMD 套件。沿用 [launch](../scripts/hybrid.py) 核对线程绑核，按 P×T 选取 0、2、4、6、8、10、12、14 的前若干个 CPU。未测试跨节点、在线改变进程数或自动调节线程数。

[计时驱动](../tools/hybrid_adaptive.cpp)在相同初场上为每种策略预热一次，每批正式计时 8 次。每轮 4 种策略各出现一次。8 轮中每种策略在每个位置各出现两次，轮内各有序相邻对也各出现两次。B 批反向遍历配置并改变策略次序。每次在 MPI 屏障后以 `MPI_Wtime` 测完整推进，取进程最大值。探测、策略选择、归约、创建线程组及本地决策记录均在计时内。场重置、串行基准、最终收集、误差检查与 CSV 输出在计时外。不剔除异常慢的轮次。所有比值在同一配置、批次和重复编号内配对。

- [策略单元测试](../tests/adaptive_policy.cpp)检查工作集阈值、移交上限、时间异常、3% 门槛及每个允许移交量的行区间覆盖。
- [双层全场测试](../tests/adaptive_fields.cpp)覆盖 0 步、单行、分区余数、63/64 步、575/576 步、连续调用、跨工作集阈值和多次重新选择，核对指针奇偶、总行数和各进程的策略一致性。[11 种布局 376 次检查](../evidence/hybrid-adaptive/fields.log)最大差 0。
- [独立 Python 基准](../tests/cli.py)含 65 步脉冲和 577 步正弦测试，自适应 8 个算例最大差 5.55×10⁻¹⁶，另验证不稳定步长被拒绝。[5 份收敛表](../evidence/hybrid-adaptive/convergence.log)均与[串行表](../evidence/convergence.csv)逐字节一致。N=128 对解析解最大误差 5.68705×10⁻⁶，联合加密末阶 2.00016。
- [512 次正式求解](../evidence/hybrid-adaptive/timings.csv)逐次检查当前层和上一层，均与串行全场差 0。预热也检查但不入表。所有场比较拒绝非有限值，绝对误差限为 1e−12。跨编译器复现优先比较误差和收敛阶。

从 Ubuntu 项目根目录运行。需要 G++、Open MPI、OpenMP、CMake、Ninja 和 Python 3.10+。命令适用于 Bash。Debug 下的 ASan 与 UBSan 命令见[混合构建说明](hybrid.md#debug-检查)，未启用泄漏检查或数据竞态检测。

```bash
set -e
cmake -S . -B build-hybrid -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build build-hybrid -j 8
ctest --test-dir build-hybrid --output-on-failure --no-tests=error
export OMP_DYNAMIC=false OMP_WAIT_POLICY=PASSIVE
for t in 1 2 4 8; do
  for p in 1 2 3 4; do
    if ((p*t<=8)); then mpirun --bind-to none -n "$p" build-hybrid/adaptive_fields "$t"; fi
  done
done
for p in 1 2 3 4 8; do
  mpirun --bind-to none -n "$p" build-hybrid/heat2d_hybrid --threads "$((8/p))" \
    --schedule adaptive-v1 verify > "build-hybrid/check-$p.csv"
  cmp "build-hybrid/check-$p.csv" evidence/convergence.csv
done
```

只做离线复算时无需 MPI。脚本校验决策、跨进程一致性、两个时间层的误差和配对顺序。[反例测试](../tests/adaptive_records.py)故意破坏临时副本中的时间、策略、移交量、候选集及记录完整性。画图需 Matplotlib，可选用 `~/.venvs/science/bin/python`。

```bash
set -e
data=evidence/hybrid-adaptive
out=build-hybrid/adaptive-replay
python3 -B scripts/adaptive_report.py "$data" "$out"
for f in summary.csv effects.csv; do cmp "$data/$f" "$out/$f"; done
python3 -B tests/adaptive_records.py -v
python3 -B scripts/adaptive_plot.py "$data" "$out/adaptive.png"
```

[重新采集](../scripts/adaptive_run.py)要求 Linux、taskset、GCC/libgomp、Open MPI 和 8 个不同的可用核心。先确认电源模式并修改标签，指定新目录。每次测得的策略和耗时都可能变化。

```bash
run=build-hybrid/new-adaptive
python3 -B scripts/adaptive_run.py build-hybrid "$run" --power 'Windows Balanced'
python3 -B scripts/adaptive_report.py "$run" "$run"
python3 -B scripts/adaptive_plot.py "$run" "$run/adaptive.png"
```

**独立练习**　给相邻两段增加一条“只有比上段策略明显更快才切换”的规则。若上段策略本轮未进入候选集，应如何处理？先预测切换次数和总耗时，再修改并用未测过的矩形网格检验，保留原有正确性标准。
