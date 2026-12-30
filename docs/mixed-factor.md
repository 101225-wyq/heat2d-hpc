# MPI 切口行向量化与水平边界优化分别能省多少时间

**固定小网格 DRNR 和原始绑核，两项一起开启时，两批中位耗时都最低。水平边界对 P90 的平均贡献更稳定。** 从 `direct-wide` 出发，单开切口行只省了约 3 和 1 µs 的中位时间，P90 反而增加约 32 和 14 µs。两项同开时，中位数降低 4.53%、4.97%，P90 降低 11.56%、4.60%。复测中，同开与只开水平边的 P90 相差仅 0.24 µs。现有数据不足以确认稳定的协同收益，保留原默认策略。

![两批中位耗时、P90 和分项贡献](../evidence/mixed-factor/comparison.png)

## 同一二进制的五个选项

每轴 256 区间，共 257 × 257 个节点，每次 96 步。4 个 MPI 进程，每进程 2 个 OpenMP 线程。固定 direct 通信策略、K = 16、原始行分工和步末屏障。下表为最慢进程的推进耗时，单位 ms，越小越好。每批每版 60 个 MPI 作业、480 次求解。[原始精度](../evidence/mixed-factor/summary.csv)

| `--exchange` | A 切口行 AVX2 | B 水平边中段分离 | 首批中位数 | 首批 P90 | 复测中位数 | 复测 P90 |
|---|---|---|---:|---:|---:|---:|
| direct，外部参照 | 关 | 关 | 1.8379 | 2.9325 | 1.9322 | 2.8620 |
| direct-wide，00 | 关 | 关 | 1.3006 | 2.0328 | 1.3802 | 1.9498 |
| direct-cut，10 | 开 | 关 | 1.2976 | 2.0652 | 1.3789 | 1.9633 |
| direct-face，01 | 关 | 开 | 1.2807 | 1.9974 | 1.3380 | 1.8599 |
| direct-tuned，11 | 开 | 开 | 1.2417 | 1.7978 | 1.3115 | 1.8601 |

原版 `direct` 不含[独立行 AVX2](mixed-cpu.md) 优化。四个实验版本都含这一优化，故用 `direct-wide` 作两因素的共同基线。单独加入独立行 AVX2 已经比原版降低中位数 29.23%、28.57%。全部开启相对原版降低中位数 32.44%、32.12%，降低 P90 38.69%、35.01%。切勿把这些总收益都归给本轮的两项改动。[上一轮三版数据](mixed-irq.md)来自其他作业，本表所有对照都在本轮内计算。

## 两项改动如何隔离

[算例](../tools/mixed_cases.hpp)采用单位正方形，热扩散率和导热系数均为 1，步长为 Δx²/8。按左、右、下、上顺序，DRNR 分别是恒温 20、对流系数 2 与环境温度 0、外法向梯度 4、对流系数 2 与环境温度 10。全局行号从 0 开始，分区分别占 0～64、65～128、129～192、193～256。

- **共用路径**　249 条不依赖接收且不属于上下边的行，内点走相同的 256 位 AVX2 行核。每步读取旧场，结果写到不重叠的新场。257 点的行距不保证对齐，255 个内点还须处理向量尾部。左、右两点保留原来的物理边界公式。
- **A 改动**　3 处分区接口两侧共 6 行，依次为 64、65、128、129、192、193。各进程主线程在接收完成后分别更新 1、2、2、1 行。只把这 6 × 255 个内点也交给宽向量循环。切口两端依然是左右物理边，切口法向数据来自相邻进程。没有提前读 halo 或改写尚在发送的旧场。
- **B 改动**　只在全局 0 与 256 行改变处理方式。下边由 rank 0 的主线程负责，上边由 rank 3 的另一线程负责。先分出四个角点，余下 2 × 255 个点按整行预选法向贡献，避开逐点判断。左边两个角点由 Dirichlet 约束，右边两个角点同时包含两面的贡献。B 不要求切口行使用 AVX2。
- **调度不变**　[模式定义](../include/heat2d/mixed_hybrid.hpp) → [推进循环](../src/mixed_hybrid.cpp)的 `sweep` 和两次 `MPI_Waitall` → [行核分派](../src/mixed_step.hpp) → [物理边与向量内点](../src/wall_sweep.hpp)。主线程每 16 条独立行尝试推进接收，切口行计算在接收完成与等待发送完成之间。线程仍在步末同步。两个开关在编译期选择行核。

[反汇编摘录](../evidence/mixed-factor/validation.log)给出实测 GCC 二进制的调用位置。无插桩路径中，两次等待之间的 `wall_row<compact,wide>` 依次是 00、01、10、11，参数顺序是 B、A。只有 A 开启时切口行分支才调用含 YMM 指令的 `independent_interior`。B 的角点分支只对全局物理边生效。不同模板的内联和代码布局仍有差异，普通路径也可能被编译器自动向量化。这里测量的是启用对应代码路径后整次推进的变化，无法据此反推单条指令或每个边界点的耗时。

## 贡献与交互

对每批的中位数或 P90 分开计算，记四个版本的同一分位耗时为 T₀₀、T₁₀、T₀₁、T₁₁。下表均为相对 T₀₀ 的**节省百分比**，正值更快，负值更慢。括号为按 MPI 作业配对重采样得到的 95% 区间。[全部点估计、区间和条件效应](../evidence/mixed-factor/effects.csv)

| 批次和指标 | 只开 A | 只开 B | 同开 | 交互项 |
|---|---:|---:|---:|---:|
| 首批中位数 | +0.23 (−4.97, 4.52) | +1.53 (−4.04, 7.22) | +4.53 (−0.17, 10.50) | +2.76 (−2.63, 9.99) |
| 复测中位数 | +0.10 (−5.91, 4.83) | +3.06 (−3.49, 7.36) | +4.97 (−2.45, 9.22) | +1.82 (−3.85, 7.79) |
| 首批 P90 | −1.60 (−10.99, 5.56) | +1.74 (−6.82, 9.51) | +11.56 (2.57, 18.94) | +11.42 (0.08, 22.50) |
| 复测 P90 | −0.69 (−6.49, 6.10) | +4.61 (−1.42, 10.59) | +4.60 (−1.51, 10.37) | +0.68 (−8.45, 9.69) |

只开 A 的节省量 a = T₀₀ − T₁₀，只开 B 的节省量 b = T₀₀ − T₀₁，同时开启节省 s = T₀₀ − T₁₁。**交互项 I = s − a − b**，等于已经启用 B 时再开 A 的节省量减去 a。若 I 为正，联合节省超过两次单独节省之和。所有百分比先以未舍入的时间算差，再除以同一批同一指标的 T₀₀。

| 节省量，µs / 96 步 | A 在 B 开启后 | B 在 A 开启后 | 交互 I | A 平均贡献 | B 平均贡献 | 同开节省 |
|---|---:|---:|---:|---:|---:|---:|
| 首批中位数 | 38.94 | 55.91 | 35.95 | 20.96 | 37.93 | 58.89 |
| 复测中位数 | 26.46 | 67.33 | 25.14 | 13.89 | 54.76 | 68.65 |
| 首批 P90 | 199.62 | 267.43 | 232.06 | 83.58 | 151.40 | 234.99 |
| 复测 P90 | −0.24 | 103.21 | 13.31 | −6.89 | 96.55 | 89.66 |

**平均贡献**按另一开关关闭和开启两种情况等权平均。A 为 a + I/2，B 为 b + I/2，两项合计等于 s，不能再加一次 I。四舍五入可能造成末位差异。

- B 的 P90 平均贡献为 151.40 µs [44.18, 253.62] 和 96.55 µs [20.65, 174.19]。两个批次的 6 个时间块均为正值。只开 B 的区间仍都覆盖零，两种统计量回答不同问题。
- A 的 P90 平均贡献在复测的三个时间块均变为负值。首批与复测交互项从 232.06 µs 降到 13.31 µs。复测去掉任意一个时间块，重新汇总的 P90 交互项范围为 −41.82～115.45 µs。[逐块与留一块复核](../evidence/mixed-factor/blocks.csv)
- 一种可能的解释是切口计算缩短后，原本在等待它的线程不再决定步末完成时间，最晚到达者可能转移到处理物理边的线程。分位数还会随慢轮组成改变。这里只测了整次推进，不能从交互项判断具体哪个线程承担了等待，更不能将其直接归因于宿主暂停。[后续采样与无采样对照](mixed-cut.md)比较了四种开关组合的切口完成和屏障到达时间，并测试将部分独立行移给同伴。

## 计时设计与不确定性

[首批环境](../evidence/mixed-factor/first/environment.txt)与[复测环境](../evidence/mixed-factor/repeat/environment.txt)均为单机 Ryzen 9 8945HX、WSL2 Ubuntu 24.04、GCC 13.3、Open MPI 4.1.6，Release 使用 `-O3 -DNDEBUG -ffp-contract=off` 和严格警告。两批使用同一二进制。按 rank 及线程编号顺序，4 组 CPU 是 (0, 2)、(4, 6)、(8, 10)、(12, 14)。MPI 关闭自动绑定，OpenMP 主动等待。程序使用 [sched_setaffinity](../tools/mixed_placement.hpp)，计时前后检查每个线程的亲和性和当前 CPU。

1. 启动作业前观测 0.4 秒，目标 CPU 的平均忙占比不超过 5%，单核不超过 25%。[首批](../evidence/mixed-factor/first/jobs.csv)和[复测](../evidence/mixed-factor/repeat/jobs.csv)各 60 个 MPI 作业，全部首次通过。该条件无法排除运行期间的宿主负载。
2. [顺序生成器](../scripts/mixed_factor_run.py)将每批分成 3 个连续时间块，每块 20 个独立启动的作业。每个作业有 8 轮，每轮五版各跑一次，相邻两次不重复。将五版编号 0～4，按 (ax+b) mod 5 做 20 种重排，a 取 1～4，b 取 0～4。每个位置每版出现 4 次，每对相邻位置的 20 种不同前后组合恰好各出现一次，包括轮与轮交界。两批顺序种子分别为 8301、8302。
3. [计时器](../tools/mixed_hybrid_bench.cpp)每次先暖机 8 步，重新分发相同初值并同步，再以 MPI_Wtime 计 96 步，取各进程耗时的 MPI_MAX。包含推进过程中的计算、通信及线程同步，排除 MPI 作业启动、分发、汇集和串行校验。仅用 plain 模式，不开线程事件采样。保留所有慢轮。[首批原始记录](../evidence/mixed-factor/first/records.csv) · [复测原始记录](../evidence/mixed-factor/repeat/records.csv)
4. [回放脚本](../scripts/mixed_factor_report.py)对每批每版全部 480 次推进求中位数和 P90，在从 0 开始的 (n−1)p 位置线性插值。表中计算的是各版分位数之差。按时间块分层，每块有放回抽取 20 个完整 MPI 作业，五版和各次重复始终配对。每批 3,000 次重采样，种子 8401、8402，每次重新计算分位数、差值、交互项和百分比分母。取 2.5% 与 97.5% 分位构成单项区间。作业内 8 次重复共用进程环境，不能作为 8 个独立作业。
5. 各区间只反映这批样本和该重采样假设下的不确定性，未做多重比较校正。同一台机器两个相邻时段仍可能相关。首批 P90 交互区间下端仅 +0.08%，复测覆盖零，现阶段不自动切换策略。

## 正确性验收

- **解析解与旋转**　五版的 [N = 16～128 收敛表](../evidence/mixed/convergence.csv)均与串行存档逐字节一致，末级最大范数收敛阶 2.00012，L₂ 阶 2.00049。另将 DRNR 逆时针旋转为 RNDR，4 种进程线程组合的[旋转对照](../evidence/mixed-hybrid/rotation-check.csv)最大误差 3.55 × 10⁻¹⁵。解析解是独立验证算例。
- **两层场**　计时前先通过 15 项测试，补跑 8×1。共覆盖 1×8、2×4、3×2、4×2、4×1、8×1 和 16 种模式。[扩展测试](../tests/mixed_parallel.cpp)累计比较 184,416 对双层场，最大差 0。另在每次正式计时后，核对第 95、96 步两个全场，4,800 次最大绝对差均为 0，门槛 10⁻¹²。
- **热量收支**　[独立热量核算](../tests/mixed_heat.hpp)用半边、四分之一角的控制体权重计算热量 E，以旧场算各面向外功率 Q，计入恒温边维持温度所需的反力及受约束角点修正。单步检查 |Eⁿ⁺¹ − Eⁿ + Δt Qⁿ|，累计检查 |Eᵐ − E⁰ + Δt ∑Qⁿ|。要求单步和子域残差小于 10⁻¹²、累计小于 10⁻¹¹。扩展测试共 57,600 个热量步，单步最大 5.14 × 10⁻¹⁵，累计最大 2.39 × 10⁻¹⁴，4,848 个有效块最大残差 3.09 × 10⁻¹⁵。
- **原绑定复验**　[五版热量表](../evidence/mixed-factor/heat.csv)逐字节相同，只存一份。每版在 256 和 1024 区间各验 DRNR 与 RNDR，合计 1,920 个热量步。目标算例 96 步中，单步最大残差 7.29 × 10⁻¹⁶，累计最大 9.71 × 10⁻¹⁶。[逐步测试](../tests/mixed_progress_heat.cpp)还从初值各自连续推进至第 1～96 步，逐一核对末两层，避免只验每次单步重启的路径。
- **回归**　[验证日志](../evidence/mixed-factor/validation.log)记录严格 Release 165/165、启用 HEAT2D_SIMD 和 ASan + UBSan 各 11/11，以及导出 `f404c3d` 后的混合边界 62/62。两种计时程序重建前后 SHA256 分别相同。[离线单元测试](../tests/mixed_factor_records.py)覆盖顺序平衡、正负交互、异常记录拒绝和三表回放。

## 复现

从项目根目录执行。需要 Linux、Bash、GCC、CMake、Ninja、Open MPI、OpenMP 和 Python 3.10 以上版本。仅离线重算表格时可直接执行下面从 `python3 -B tests/mixed_factor_records.py -v` 起的命令，先设置 `b=build-par` 即可。绘图另需 Matplotlib 和中文字体，按环境调整 Python 路径。跨环境允许图片字体或小数末位不同，应核对误差阈值。本机同环境三表与图像可逐字节复核。

```bash
set -eo pipefail
b=build-par
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON -DHEAT2D_SIMD=OFF \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 6
ctest --test-dir "$b" --no-tests=error --output-on-failure -j 12
OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE OMP_PROC_BIND=FALSE \
  mpirun --bind-to none -n 8 "$b/mixed_hybrid_tests"
export OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=ACTIVE OMP_PROC_BIND=FALSE
for mode in direct direct-wide direct-cut direct-face direct-tuned; do
  mpirun --bind-to none -n 4 "$b/heat2d_mixed_hybrid" --exchange "$mode" --poll-rows 16 verify > "$b/eigen-$mode.csv"
  cmp evidence/mixed/convergence.csv "$b/eigen-$mode.csv"
  mpirun --bind-to none -n 4 "$b/mixed_progress_heat" 96 "$mode" --cpus 0 2 4 6 8 10 12 14 > "$b/heat-$mode.csv"
  cmp evidence/mixed-factor/heat.csv "$b/heat-$mode.csv"
  OMP_WAIT_POLICY=PASSIVE python3 -B tests/mixed_rotation.py "$b" --exchange "$mode" --poll-rows 16 > "$b/rot-$mode.csv"
  cmp evidence/mixed-hybrid/rotation-check.csv "$b/rot-$mode.csv"
  echo "Matched heat, rotation, eigen $mode"
done
python3 -B tests/mixed_factor_records.py -v
d=evidence/mixed-factor
out="$b/factor-replay"
python3 -B scripts/mixed_factor_report.py "$d" "$out"
for t in summary effects blocks; do
  cmp "$d/$t.csv" "$out/$t.csv"
done
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_factor_plot.py "$out" "$out/comparison.png"
cmp "$d/comparison.png" "$out/comparison.png"
echo "Matched 3 CSVs and figure"
```

重新采集要使用相同的 CPU 编号、拓扑和可用的 AVX2，关闭其他重负载。HEAT2D_SIMD 控制早期 SIMD 实验，本轮采用 GCC x86-64 局部目标属性。CPU 不支持时求解器有回退路径，基准程序会拒绝给回退结果标注 AVX2。以下命令接上一个 Bash 会话，每次使用全新目录，避免覆盖存档。重测时不要以和存档相同的耗时作为通过条件。

```bash
fresh=$(mktemp -d "$b/factor.XXXXXX")
python3 -B scripts/mixed_factor_run.py "$b" "$fresh" first repeat
python3 -B scripts/mixed_factor_report.py "$fresh" "$fresh"
OPENBLAS_NUM_THREADS=1 ~/.venvs/science/bin/python -B scripts/mixed_factor_plot.py "$fresh" "$fresh/comparison.png"
cat "$fresh/summary.csv" "$fresh/effects.csv"
```
