# 强连接移到哪里，首扫方向会改变

**H123～H124 · 2026-12-29 · `75711de`**　串行 Backward Euler / PCG 新增 `sweep-geometry`。两个历史误选都由 YXY 改为 XYX。按三批共 80 轮汇总，偏心三连省 32 次迭代、1.07% 时间，四连省 31 次迭代、0.64% 时间。**迭代降幅清楚，时间收益很小。** 继续把新规则作为可选项，默认仍为 Jacobi。

| 历史算例 | 32 步迭代 | 选择中位 µs | 整次中位 ms | P90 ms | 同轮新法更快 |
|---|---:|---:|---:|---:|---:|
| 28×28 偏心三连 16/8 | 416 → 384 | 21.64 → 20.86 | 98.40 → 97.35 | 107.45 → 105.03 | 50/80 |
| 32×32 四连 24/16 | 480 → 449 | 25.77 → 25.40 | 144.01 → 143.09 | 161.43 → 159.42 | 59/80 |

表中每轴数字是区间数，16/8 等表示 X、Y 压缩倍率。箭头前为[上轮规则](cost.md) `sweep-cost`，后为 `sweep-geometry`。主批、反序、专项分别 20、20、40 轮，同一组 80 个值合并后取中位与第 72 小值。计时含选择成本。下图只画主批次。

![五种方法的实测对照，首扫选择、成本比、总迭代、选择耗时、中位耗时及同轮胜数](../evidence/geometry/comparison.png)

## 三批结果怎样解读

| 算例 | 主批旧 → 新 ms | 反序旧 → 新 ms | 专项旧 → 新 ms | 合并同轮差中位 ms | 差值第 31～50 顺序统计量 ms |
|---|---:|---:|---:|---:|---:|
| 偏心三连 | 104.06 → 98.67 | 97.05 → 96.93 | 97.58 → 95.70 | −1.07 | [−2.09, −0.11] |
| 四连 | 139.89 → 142.77 | 148.69 → 145.33 | 143.56 → 142.89 | −1.31 | [−2.53, −0.48] |

- **偏心三连**　[逐步历史](../evidence/geometry/history.csv)里 YXY 每步 13 次，XYX 每步 12 次，少 7.69%。两种固定方向在 80 轮中的推进分摊成本为 YXY 236.50、XYX 250.60 µs/次。固定 XYX 整次中位数比固定 YXY 低 2.17%，赢 65/80 轮。
- **四连**　YXY 每步 15 次，XYX 有 31 步为 14 次、1 步为 15 次，少 6.46%。固定方向的推进分摊为 YXY 298.90、XYX 315.84 µs/次，刚够抵消额外成本。首批新法慢 2.06%，但同轮赢 13/20，后两批中位数均改善。单看固定方向，XYX 合并中位数低 1.15%，只赢 44/80，同轮差区间 [−1.57, +0.90] ms 跨零。**四连的方向优势仍有不确定性。**
- **统计限制**　差值为同轮新减旧，负值有利。若配对差连续、独立且同分布，80 轮的第 31、50 项给出约 96.7% 的中位数覆盖率。共享机器、相邻轮和批次漂移可能破坏这些假设。三批不等权，专项占一半。追加专项源自主批次信号分歧，仅复核已知问题。

| 组别 | 总迭代旧 → 新 | 选择中位 µs | 各组整次中位数之和 ms | 节时 | 最快固定方向命中 |
|---|---:|---:|---:|---:|---:|
| 主批 16 组 | 7,339 → 7,060 | 24.35 → 23.65 | 2,097.11 → 2,089.39 | 0.37% | 7 → 12 |
| 其中 14 组新组合 | 6,443 → 6,227 | 24.35 → 23.65 | 1,853.16 → 1,847.95 | 0.28% | 7 → 10 |
| 其中 9 组换向 | 4,128 → 3,849 | 23.28 → 23.08 | 1,195.34 → 1,183.82 | 0.96% | 2 → 7 |
| 同 9 组反序复测 | 4,128 → 3,849 | 24.42 → 23.74 | 1,163.22 → 1,153.91 | 0.80% | 1 → 8 |

主批子集有重合。选择列取组内中位数后再跨组取中位数。14 个新组合没有用于标定，其中部分沿用已知布局。迭代比预测的平均绝对误差从 0.0299 降至 0.0138，推进时间比从 0.0347 降至 0.0238。全部固定 XYX、固定 YXY 在新组合的中位时间合计分别为 1,856.29、1,844.89 ms。固定 YXY 仍比新规则快约 0.17%。本批次没有充分证据把新模型作为通用默认值。

[主批逐轮](../evidence/geometry/samples.csv) · [五法汇总](../evidence/geometry/summary.csv) · [反序逐轮](../evidence/geometry/repeat.csv) · [两批配对](../evidence/geometry/pairs.csv) · [专项逐轮](../evidence/geometry/focus.csv) · [汇总核验日志](../evidence/geometry/validation.log)

后续[固定网格试验](transient.md)改变时间步和初温，核对两组临界误判、逐次真实残差及首扫选择开销。

## 位置和长度的独立对照

[网格生成](../tools/pair_layout.hpp)新增 `run-X-Y-K`。从零起算，X、Y 分别是两个方向第一条短间距的下标，K 为每方向连续短间距的条数。例如 `run-7-18-3` 覆盖 X 的 7～9 和 Y 的 18～20。这里的三连对应四个节点，四连对应五个节点。

[控制试验](../scripts/geometry_probe.py)固定物理初温、热源、终止时刻与精度。每轴 $n=28,32,36$ 个区间，倍率 $(16,8),(24,16),(32,16)$，11 种起始下标配对和 2 种长度，共 198 组。移动时保持每轴间距集合不变。加长时保持两轴起点下标和短间距 $1/(nr)$ 不变，其余区间平分余长。普通步长和部分节点坐标会随之改变。保持相同解析初温函数，各节点上的初始数值会随位置重新采样。

![198 组单独比较 X 与 Y 首扫的实际迭代降幅。列为起点，行内三连与四连成对](../evidence/geometry/controls.png)

- **位置**　固定区间数、倍率、长度后，18 个分组各有 11 种位置。按组计算最大与最小总迭代数之差，XYX 的中位极差为 64 次，YXY 为 51 次。28 区间、16/8 倍、三连时，贴墙、中心附近和偏心布置的 XYX/YXY 总迭代分别为 438/446、376/395、384/416。X 的迭代节省比例从 1.79%、4.81% 到 7.69%，最后一组跨过本机成本门槛。
- **长度**　99 对起始下标相同的三连和四连，四连减三连的总迭代差中位数为 XYX +2、YXY +15。75 对的 X 相对节省比例上升、9 对持平、15 对下降。变化中位数为 +1.97 个百分点，范围 −7.14 至 +6.94 个百分点。仅凭链长不能判断首扫轴。
- **解释边界**　移动强链会改变离散矩阵、控制体权重和初始残差在各个模态的分量。即使倍率相同，PCG 达到停止阈值所需的整数步数也可能不同。本试验量化了位置与长度的联合作用，尚未分离特征值聚集和残差投影的贡献。见[固定法原始记录](../evidence/geometry/probe.csv)与[配对结果](../evidence/geometry/controls.csv)。

## 如何选择方向

[实现](../src/preconditioner_selection.hpp)沿用[上一版](cost.md)的切线权重、双阈值和分块回退。强连接按装配后跨切线的自由节点热导之和判定。每轴用较低中位数归一化，2 倍计入分块特征，8 倍计入扫线特征。新增最长强链起点和[报告字段](../include/heat2d/implicit.hpp) `geometry_used`。在每次 `advance_implicit` 内只决策一次，不在 PCG 迭代中切换，沿用[对称正定扫线](dual.md)。

**适用范围**　只有以下条件同时满足时启用插值，其余输入沿用旧判据。选择器仅读取装配结果，不识别算例名称。

1. 消元后两轴都有 $n$ 条切线，$28\le n\le36$。两轴各只有一个高强段，长度 $k$ 相同且为 3 或 4。没有额外的 2 倍强边。每轴段内和段外各自权重一致，允许 $10^{-10}$ 相对舍入差。
2. 每轴起点 $s$ 距较近端的剩余普通间距数 $w=\min(s,n-s-k)$ 满足 $3/16\le w/n\le5/16$。这一带覆盖两端附近的四分之一位置。中心、贴墙及更长链保持原策略。
3. 设强段对普通段的热导比为 $q$，反推等效压缩倍率 $r=[q(n-k)+k]/n$。这条关系来自均质网格，对非均质材料仅是代理特征。强轴与弱轴的倍率 $(H,L)$ 必须位于三个标定点 $(16,8),(24,16),(32,16)$ 的闭三角形内。标定范围约束网格特征，真实时间步、材料与右端的变化仍会影响精度和速度。

**拟合**　令 $a=\lfloor n/4\rfloor$。每个网格规模、倍率和链长组合只用 $(a-1,a),(a+1,a),(a,a-1),(a,a+1)$ 四个邻近起点。把强轴先扫和弱轴先扫的总迭代数记作 $I_H,I_L$，将四个 $\ln(I_L/I_H)$ 排序，取第二小值并保留四位小数。三个或更多位置都支持某一降幅时，这一保守估计才达到该降幅。[标定脚本](../scripts/geometry_fit.py)从 72 组生成 18 个数。历史问题用于确定研究范围，不计入这 72 组，也不算作独立验证。其余位置用于对照分析。

| 区间 | 链长 | 16/8 | 24/16 | 32/16 |
|---:|---:|---:|---:|---:|
| 28 | 3 | 0.0800 | 0 | 0.0424 |
| 32 | 3 | 0.0457 | 0.0623 | 0.0535 |
| 36 | 3 | 0.0124 | 0 | 0 |
| 28 | 4 | 0.1097 | 0.0551 | 0.0410 |
| 32 | 4 | 0.0941 | 0.0669 | 0.0579 |
| 36 | 4 | 0.0645 | 0 | 0.0270 |

**插值与打平点**　三个倍率点的重心权重依次为 $(16-L)/8,(2L-H)/8,(H-L-8)/8$。先按行计算加权和，再在相邻两个 $n$ 上线性插值。X 轴更强时取正号，Y 轴更强时取负号，得到 $g\approx\ln(I_Y/I_X)$。用上一轮本机标定的每节点每次成本 289、273 ns 比较

$$
\widehat{I_X/I_Y}=e^{-g},\qquad \widehat{T_X/T_Y}=e^{-g}\,289/273.
$$

成本比小于 1 才选 XYX，意味着预期迭代降幅需要超过 5.54%。其余情况选 YXY。模型估计推进时间，实测评价使用整个求解调用。偏心三连预测节省 7.69%，实测 7.69%。四连预测 6.47%，实测 6.46%。

[Python 复核](../scripts/geometry_report.py)直接使用间距下标和压缩倍率，独立重建选向。再用 SciPy 1.18.1 的 `LinearNDInterpolator` 验证 810 个域内点和 2,844 个域外点，域内最大差为 $1.39\times10^{-17}$。可对照 [SciPy 的重心插值实现](https://github.com/scipy/scipy/blob/v1.14.1/scipy/interpolate/interpnd.pyx#L341-L365)。C++ 不依赖 SciPy。

## 耗时与误判

[主批设计](../scripts/geometry_run.py)在同一可执行文件中比较无预条件、固定 XYX、固定 YXY、旧规则与新规则。16 组中 11 组启用位置插值，9 组改变方向。主批 1,600 次，按算例反序重跑所有换向组 900 次，两组历史问题再测 400 次，合计 **2,900 次正式求解**。198 组位置与长度试验用于研究迭代变化，未混入墙钟计时。

- Ubuntu 24.04 WSL2，Ryzen 9 8945HX，固定逻辑 CPU 8，单线程，未锁频。G++ 13.3，Release `-O3 -DNDEBUG -ffp-contract=off`。每组新进程，先做正向与转置审计，各方法预热一次。组内按[正反 Williams 顺序](../tools/accuracy_measure.hpp)每 10 轮平衡方法位置与相邻顺序。
- `steady_clock` 计量整个 `advance_implicit`，含装配、选择、因子分解和推进，初温复制、逐步审计与写盘在计时外。`decision_ns` 已计入 `selection_ns`。两版共用特征收集和固定扫线内核，选择耗时差也含计时噪声。无预条件仅用于对照。最快方向根据两个固定法的**整次中位数**判定，预测比对照的是**推进时间**。
- 临界点仍有误选。主批 30 区间 `run-8-19-3` 17/9 与 32 区间 `four-chain` 26/16 的预测成本比为 0.998、0.992，固定法实测推进比为 1.027、1.022，二者均选了 X。中心四连 26/16 触发回退，仍错过 X。方向相同的两种自动法也可出现毫秒级差距，不能把跨批次的全部变化归因于选向。

## 数值与热量验收

沿用[解析解及参数](cost.md#试验设计与验收)。单位正方形四边绝热，导热系数和体积热容量为 1，体热源 0.25，三个余弦模态叠加。Backward Euler 走 32 步至 $1/64$，$\Delta t=1/2048$。PCG 每步最多 2,000 次，重算真实相对残差。由[坐标、面通量和控制体](../tools/accuracy_case.hpp)独立核算每步储热增量加净流出再减热源。下表给出主批原向 2,560 步的最大值，另有 2,560 步转置审计。

| 指标 | 实测最大值 | 验收 |
|---|---:|---:|
| 终温相对连续解析解的绝对误差 | 2.773×10⁻³ | ≤0.003 |
| 同组五法解析误差极差 | 1.590×10⁻¹² | 各法与无预条件差 <10⁻⁹ |
| 末两层温度与无预条件、转置还原、独立离散谱解的绝对差 | 4.958×10⁻¹²、3.369×10⁻¹²、6.114×10⁻¹² | 各 <10⁻⁹ |
| 相对残差 | 9.99848×10⁻¹⁴ | ≤10⁻¹³ |
| 节点、分区、全域单步热量差绝对值 | 2.110×10⁻¹⁵、1.243×10⁻¹⁴、1.6571×10⁻¹⁴ | 各 <10⁻¹² |
| 累计热量差绝对值 | 4.108×10⁻¹³ | <10⁻¹¹ |

1. [基准驱动](../tools/direction_bench.cpp)核对自动法与所选固定法的末两层温度、逐步迭代数和真实残差历史，完全一致。每次计时后核对结果与自身审计。反序和专项复测与原批次的温度及历史记录逐字节一致。[独立谱解](../scripts/selector_verify.py)还核对了位置试验的 198×5 份两层场，最大差 9.844×10⁻¹²，终温最大解析误差 0.002851，累计热量差最大 5.478×10⁻¹³。
2. [选向单测](../tests/selector_tests.cpp)有 62 组等价对照和 4 组超限保护。[独立稠密参考](../tests/implicit_reference.py)比较 14×325 个标准结果、40 个转置相关结果和 48 个强链相关结果，共 4,638 次。标准算例容差 10⁻¹²，最大温差 2.91×10⁻¹¹。强链中偏心三连、四连的最大温差为 8.314×10⁻¹²、1.453×10⁻¹¹。小网格走回退路径，插值生效的正式网格由固定法与谱解交叉核对。
3. [非均质材料与混合边界](../evidence/geometry/balance.csv)另跑 14 法 × 5 组 × 200 步，容差 10⁻¹⁵。全方法最大全域单步和累计热量差为 3.652×10⁻¹⁴、9.163×10⁻¹³。
4. 从代码提交干净构建，Release 串行 80/80、无 Python 66/66、ASan + UBSan 80/80、启用 OpenMP 与 MPI 288/288。全配置回归覆盖既有并行功能，本轮新增选向只在串行隐式法中计时。测量与干净构建的二进制相同。用留存计时复算、重跑位置试验和热量检查，9 份 CSV 和 2 张图逐字节一致。

## 复现与修改

在 Heat2D 根目录用 Bash 运行。常规记录检查只需 Python 3.9+ 标准库。`geometry` 基准要求网格触发扫线，0 表示只做审计与预热，正式运行取 10 的倍数。材料 CLI 对任意原支持的网格可选 `sweep-geometry`。

```bash
b=build-geometry
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j10
ctest --test-dir "$b" --no-tests=error --output-on-failure -j5
"$b/heat2d_material" implicit examples/two_layer.csv 10 0.04 D:100 D:20 N:0 N:0 \
  1e-13 2000 sweep-geometry > "$b/material-geometry.csv"
"$b/heat2d_direction" geometry offset-chain 28 28 16 8 32 .003 1e-13 0 > "$b/quick.csv"
"$b/heat2d_direction" geometry four-chain 32 32 24 16 32 .003 1e-13 0 > "$b/four.csv"
python3 -B scripts/geometry_fit.py
python3 -B scripts/geometry_report.py --data evidence/geometry
python3 -B scripts/geometry_repeat.py --data evidence/geometry
python3 -B scripts/geometry_focus.py --data evidence/geometry
```

重建布局、三批计时和图。先用 `taskset -pc $$` 核对 CPU 8 是否可用。实测环境为 Python 3.12.3、NumPy 2.5.5、SciPy 1.18.1、Matplotlib 3.11.2。仅 `--check-interpolation` 需要额外的 SciPy 插值对照。新建目录保留原始记录。

```bash
set -e
PY="$HOME/.venvs/science/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cpu=8
work=$(mktemp -d "$b/geometry.XXXXXX")
d="$work/report"
mkdir "$d"
exe="$b/heat2d_direction"
python3 -B scripts/geometry_probe.py --exe "$exe" --raw "$work/probe" --jobs 5 --out "$d/probe.csv"
python3 -B scripts/geometry_fit.py --probe "$d/probe.csv" --out "$d/controls.csv"
python3 -B scripts/geometry_run.py --exe "$exe" --out "$work/raw" --cpu "$cpu"
"$PY" -B scripts/geometry_verify.py --raw "$work/raw" --out "$d" --probe "$work/probe" --check-interpolation
"$PY" -B scripts/geometry_repeat.py --data "$d" --cpu "$cpu" --exe "$exe" \
  --raw "$work/repeat" --reference "$work/raw"
"$PY" -B scripts/geometry_focus.py --data "$d" --cpu "$cpu" --exe "$exe" \
  --raw "$work/focus" --reference "$work/raw"
"$PY" -B scripts/geometry_plot.py --data "$d/summary.csv" --out "$d/comparison.png"
"$PY" -B scripts/geometry_controls_plot.py --data "$d/controls.csv" --out "$d/controls.png"
python3 -B tests/implicit_reference.py "$b/heat2d_material"
for m in none jacobi line-x line-y line-add line-xyx line-yxy block-xy block-auto block-var adaptive-v1 adaptive sweep-cost sweep-geometry
do
  "$b/material_balance" implicit "$m" > "$work/$m.csv"
done
python3 -B - "$work" <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, 'scripts')
from pair_report import VAR_METHODS, read, table
w = Path(sys.argv[1])
rows = [dict(method=m, **r) for m in (*VAR_METHODS, "adaptive-v1", "adaptive", "sweep-cost", "sweep-geometry")
        for r in read(w/(m+'.csv'))]
(w/'report'/'balance.csv').write_text(table(rows))
PY
```

复算时 C++ 使用已冻结常数，Python 用仓库内 `evidence/geometry/probe.csv` 重建同一组常数。新生成的 `$d/probe.csv` 用来比较当前环境的标定结果，不会自动改写模型。跨机器需重新检查每次迭代成本，另留数据检验新模型。[完整回归命令](variable.md#工程回归)使用本页的 `b`。下一步可在固定布局上改变初始温度模态和时间步，观察每步最后几次真实残差何时跨过停止线，检验网格特征以外的影响。
