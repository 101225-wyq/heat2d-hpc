# 双向扫线少迭代多少才值得换向

**H121～H122 · 2026-12-29 · `5bf8a2e`**　串行 Backward Euler / PCG 新增 `sweep-cost`。在上轮反复退步的 28×28 区间、`triple` 加密 32/16 算例上，它选择 YXY，替代 `adaptive` 的 XYX。**迭代从 410 增至 416 次，两批中位总耗时却分别降低 4.99% 和 4.96%。** 同轮合计赢 31/40 次。

固定 XYX 只省 1.44% 的迭代。主批次的固定 XYX 每次分摊 228.35 µs，固定 YXY 只用 216.03 µs，前者至少需要少 5.39% 的迭代才能打平。模型事先估计可省 3.65%，低于本地标定的 5.54% 门槛。复测中两种固定方向的推进时间比接近 1，实测优势大小仍受计时波动影响。

| 样本 | 总迭代，旧 → 新 | 选择 µs，旧 → 新 | 整次中位 ms 之和，旧 → 新 | 节省 | 同轮新法更快 |
|---|---:|---:|---:|---:|---:|
| 主批次全部 17 组 | 7,276 → 7,329 | 17.36 → 21.63 | 1,841.32 → 1,800.37 | 2.22% | 205/340 |
| 其中 14 组未参与标定 | 5,831 → 5,878 | 17.15 → 21.40 | 1,460.89 → 1,430.52 | 2.08% | 170/280 |
| 其中 9 组换向 | 3,848 → 3,901 | 17.51 → 21.71 | 971.26 → 934.62 | 3.77% | 123/180 |
| 同 9 组反序复测 | 3,848 → 3,901 | 17.91 → 22.38 | 997.02 → 979.07 | 1.80% | 121/180 |

各组按运行一次等权累加，不同子集有重叠。选择开销取各组中位数的中位数，已包含在整次时间内。主批次 `decision_us` 由 3.22 增至 7.47，含提取切线的 `selection_us` 增约 4.28，最高只占单组总时间中位数的 0.029%。相同方向的 8 组合计差 0.49%，每组配对区间都跨零，不能将这部分差距归因于选向改进。

主试验中最快固定方向的命中数从 11/17 升至 14/17，独立组合从 9/14 升至 11/14。全部固定 XYX 或全部固定 YXY 的总中位数之和分别是 1,876.70、1,837.95 ms。结论仅涉及已经决定扫线后的两种顺序，其他预条件器未参与本轮竞速。

![17 组 XYX 与 YXY 推进成本预测及选择前后总耗时](../evidence/cost/comparison.png)

[逐轮数据](../evidence/cost/samples.csv) · [固定法和自动法汇总](../evidence/cost/summary.csv) · [逐步真实残差](../evidence/cost/history.csv) · [反序复测](../evidence/cost/repeat.csv) · [同轮差与分位数](../evidence/cost/pairs.csv) · [验证记录](../evidence/cost/validation.log)

后续[强连接位置与长度试验](geometry.md)保留本页基线，单列偏心三连与四连的三批复测和新组合的预测误差。

## 一次预报，两条固定计算路径

[前一轮](tune.md)已把 4 倍弱加密下的分块选择与强链扫线分开。`adaptive` 在两轴最长强链一样长时，若 X 的三连边瓶颈比 Y 高出 12.5% 就用 XYX。本轮增加显式选项 `sweep-cost`，保留 `adaptive`、`adaptive-v1` 和默认 Jacobi。任一方向出现连续三条达到 8 倍门槛的切线，就比较两个方向。其余仍按原 2 倍门槛选 `block-var` 或 `block-auto`。

**比较的量**　X 代表 `line-xyx`，Y 代表 `line-yxy`。每次应用都做三次解线，后两次修正剩余残差。两种对称顺序使用相同的两套线分解。[原有推导](dual.md)说明为何保持对称。[求解入口](../src/implicit.cpp)每次装配只选择一次，迭代过程中不切换，也不试解。记 $I_X,I_Y$ 为 32 步总迭代数，$N$ 为自由节点数。推进成本估计为 $T_d=N c_d I_d$。代入局部标定的 $c_X=289$、$c_Y=273$ ns/节点/迭代，得到

$$
R_I=\widehat{I_X/I_Y}=\exp(-g), \qquad
R_T=\widehat{T_X/T_Y}=\frac{289}{273}R_I .
$$

$R_T<1$ 才选 X，平手选 Y。X 必须预期减少超过 $1-273/289=5.54\%$ 的迭代。模型只需要相对降幅，不预测绝对迭代数。它忽略两种方向的准备时间差。最终评价仍用包括装配、选择和分解的整次耗时。[报告接口](../include/heat2d/implicit.hpp)将两个比值保存在 `predicted_iter_ratio` 和 `predicted_cost_ratio`。未比较方向时两者为零。

**网格特征**　[实现](../src/preconditioner_selection.hpp)累加自由节点间跨切线的 $-A_{ij}=\Delta t G_{ij}$，每轴分别除以较低中位数。三条连续比值的最小值表征整段最弱的连接，再取所有窗口中最大的最小值。达到 8 的轴用此瓶颈作为 $q$，没有这类长链的轴用其归一化峰值，没有切线时取 1。由此把一个强链与另一轴分散的强边也纳入比较。

| 输入 | 截断后的 $d=\log_2(q_x/q_y)$ | $g$ 估计 $\ln(I_Y/I_X)$ |
|---|---|---|
| 两轴都有长链 | 限于 $[-3,3]$ | $0.037d$ |
| 只有 X 有长链 | 限于 $[-4,4]$ | $0.069+0.068d$ |
| 只有 Y 有长链 | 限于 $[-4,4]$ | $-0.069+0.068d$ |

交换两轴时迭代预测比互为倒数。机器上的单位成本不会随坐标名一起交换，所以对称网格也可能两次都选 Y。截断只约束远离标定区的外推幅度。

### 模型如何标定

[标定脚本](../scripts/cost_calibrate.py)仅读取主试验之前的文件。每个历史网格批次内，分方向取 $(t_\mathrm{total}-t_\mathrm{setup})/(NI)$ 的中位数，再对 [12 组](../evidence/selector/samples.csv)、[12 组预试](../evidence/tune/pilot.csv)、[18 组](../evidence/tune/samples.csv)和[3 组复测](../evidence/tune/repeat.csv)共 45 组各给一票。两项结果为 289.095 和 272.502 ns，取整后写入 C++。这包含右端更新、向量运算和真实残差检查等摊销。重复布局也按不同批次计票，45 组中有相同网格。

另用旧程序 `d7ce1f9` 的七法入口补跑 [10 组](../evidence/cost/pilot.csv)，只取两个固定方向的迭代数与数值检查。用压缩倍率的对数比 $d_r=\log_2(r_x/r_y)$ 作为标定特征，应用端用实际装配的 $d$，两者会因普通间距、短段数和物性不同而有偏差。

- 在 8 组加密倍率不等、无额外孤立边的双向长链上，取 $\ln(I_Y/I_X)/d_r$ 中位数 0.03714。去掉旧反序复测的重复记录。
- 在 7 组等倍率单向长链上，按长链方向统一符号，取对数比的中位数 0.06899。再对 3 组不等倍率 X 长链，用扣除截距后的斜率中位数 0.06796。Y 长链按交换轴处理。新增预试的 `x-extra` 只作诊断。
- 当前系数针对本机小网格的工程估计。更换数据布局、CPU、精度、步长或右端后，应重新测两种固定顺序。可对照 SciPy 的[预测成本](https://github.com/scipy/scipy/blob/v1.14.1/scipy/signal/_signaltools.py#L1088-L1102)与[实测分支](https://github.com/scipy/scipy/blob/v1.14.1/scipy/signal/_signaltools.py#L1276-L1284)。这里独立实现，未引入 SciPy 运行依赖。

## 为什么有些布局仍然退步

模型预测的固定 XYX/YXY 迭代比、推进时间比在 14 个新组合中的绝对误差中位数分别为 0.0220、0.0299，最大为 0.0465、0.0688。17 组实测单位迭代成本比的中位数为 1.060，范围 1.046～1.134。模型取 1.059。即使迭代估得准，预测成本只相差几个百分点时仍容易判错。

以下仅列改变首扫方向的 9 组。Δ 是同轮 `sweep-cost` 减 `adaptive` 的差值中位数，单位 ms，负数表示新法更快。每批 20 轮。反序仅指网格的启动次序反转，各组内部都轮换五个方法。

| $n$ 与布局 | $r_x/r_y$ | 方向 | 迭代旧 → 新 | 主批次 Δ | 反序 Δ | 两批胜数 |
|---|---|---|---:|---:|---:|---:|
| 28 triple | 32/16 | X → Y | 410 → 416 | −3.82 | −5.75 | 16 + 15 |
| 28 triple | 24/16 | X → Y | 408 → 416 | −3.81 | −3.52 | 17 + 14 |
| 28 triple | 48/24 | X → Y | 416 → 418 | −5.62 | −3.51 | 17 + 18 |
| 32 edge-chain | 32/16 | X → Y | 480 → 507 | −0.13 | −0.05 | 11 + 11 |
| 28 offset-chain | 16/8 | X → Y | 384 → 416 | +0.97 | +2.66 | 6 + 3 |
| 32 four-chain | 24/16 | X → Y | 449 → 480 | +1.58 | +1.48 | 5 + 4 |
| 28 x-chain | 8/32 | X → Y | 416 → 384 | −13.09 | −11.75 | 18 + 19 |
| 28 y-chain | 32/8 | Y → X | 416 → 384 | −1.90 | −2.39 | 15 + 19 |
| 28 y-extra | 24/16 | X → Y | 469 → 480 | −4.11 | −4.64 | 18 + 18 |

- **单轴强链与分散强边相遇**　`x-chain` 8/32 中，Y 虽然没有长链，两个孤立峰仍很强。按峰值修正后，模型预测 X 要多迭代 6.6%，实测多 8.3%。改用 Y 后两批合计赢 37/40 轮。反向的 `y-chain` 则改用 X，首批独立固定法略偏向 Y，复测改为 X。固定法的胜者和两个自动法的实测排序可能不同。
- **偏心与四连边**　`offset-chain` 16/8 预测 X 少 3.67% 的迭代，实际少 7.69%。`four-chain` 24/16 预测少 2.16%，实际少 6.46%。两者都跨过主批次各自的打平门槛 4.99%、5.64%。模型把三连和四连都压成同一个最弱连接指标，又不记录离墙距离和初始残差分布，容易低估这些布局的 X 收益。具体物理位置和残差投影的因果贡献仍需单因素对照。
- **统计口径**　主批次这两组总中位数分别少 0.95、0.60 ms，同轮配对却分别只有 6、5 胜。复测总中位数分别增加 2.63%、1.96%。不能只用两列中位数相减判断改善。`edge-chain` 32/16 两批接近打平，复测 P90 由 153.71 升至 179.63 ms，不支持稳定降低长尾的结论。

[配对计算](../scripts/cost_pairs.py)另取同轮差升序第 6、15 项为区间。在独立、连续且同分布的差值假设下，二项分布给出的中位数覆盖率约为 95.86%。轮换和共享机器可能引入相关性，这里仅用作波动参考。两批均整段低于零的有 5 组，`four-chain` 两次整段高于零，`offset-chain` 只有反序整段高于零。保留原默认值和两版自动规则，未用这 14 组新数据反调参数。下一轮优先固定倍率和初温，单独移动长链或改变连续长度，再用新算例判定是否应在预测接近打平时保留原方向。

## 试验设计与验收

**试验矩阵**　[批次表](../scripts/cost_run.py)有 3 个历史对照和 14 个未用于标定的网格、布局、倍率组合。部分布局类型在标定中出现过。每轴 28 或 32 个区间，短间距为 $1/(nr)$，其余间距等分剩余长度，压缩倍率覆盖 4、8、12、16、24、32、48、64。[布局构造](../tools/pair_layout.hpp)以从零开始的间距下标定义。`triple` 在中心附近连续三段，`edge-chain` 紧贴低端，`offset-chain` 分别在 X 低侧和 Y 高侧偏心加密，`four-chain` 两轴均连续四段。`x-chain` 在 X 轴三连、Y 轴两段分离，`x-extra` 在两轴三连之外给 X 添加一个孤立短段。`y-` 版本互换方向。

**计时**　Ubuntu 24.04 WSL2，Ryzen 9 8945HX，逻辑 CPU 8，串行单线程，未锁频。G++ 13.3、Release `-O3 -DNDEBUG -ffp-contract=off`。每组新进程，在计时前分别审计原问题、转置问题，再预热。五法包括无预条件参考、两种固定扫线、`adaptive` 与 `sweep-cost`。[轮换顺序](../tools/accuracy_measure.hpp)用 10 轮正反 Williams 设计重复两遍，各方法占每个位置 4 次，各有序相邻配对出现 4 次。P90 为第 18 小值。`steady_clock` 包住整次 `advance_implicit`，不含初温复制、场导出和逐步热量审计。`decision_ns` 是 `selection_ns` 的一部分，两者已包含在准备和总耗时内。两版共用特征扫描，只有新法计算预测比。旧规则是同一二进制中的基线。

[复测](../scripts/cost_repeat.py)取所有预测改变首扫方向的组合，启动次序反转，不按胜负挑选。主批次 1,700 次、复测 900 次正式计时。每次检查本次结果与自身审计的两层温度、选择、总迭代和最大真实残差完全相同。两种自动法审计运行的末两层场与选定固定法完全一致，32 步迭代和真实残差序列也完全一致。主批次原向与转置各审计 2,720 步，复测各 1,440 步。两批相同输入的原向两层场与历史文件逐字节相同。

**算例与独立验证**　单位正方形绝热，导热系数和体积热容量取 1，体热源为 0.25。用下式在 $t=0$ 初始化，以后向 Euler 走 32 步至 $1/64$，$\Delta t=1/2048$。各组 PCG 相对容差 $10^{-13}$，每步上限 2,000。

$$
\begin{aligned}
u(x,y,t)={}&1+0.25t+e^{-2\pi^2t}\cos(\pi x)\cos(\pi y)\\
&+0.10 e^{-13\pi^2t}\cos(3\pi x)\cos(2\pi y)
 +0.05 e^{-4\pi^2t}\cos(2\pi x).
\end{aligned}
$$

[独立谱解](../scripts/selector_verify.py)从间距离散重建末两层，[热量核对](../tools/accuracy_case.hpp)由坐标重算控制体和面通量，逐步核对储热增量减源项加净流出。下表是主批次原向记录的最大值。转置另外执行同一数值门槛。

| 核对项 | 实测 | 门槛 |
|---|---:|---:|
| 终温最大解析误差 | 2.763×10⁻³ | ≤0.003 |
| 同组各法解析误差极差 | 1.412×10⁻¹² | 每法相对无预条件参考 <10⁻⁹ |
| 两层场相对无预条件参考、转置、独立离散解的最大绝对差 | 5.551×10⁻¹²、3.652×10⁻¹²、1.330×10⁻¹¹ | 各 <10⁻⁹ |
| 重算相对残差 | 9.99971×10⁻¹⁴ | ≤10⁻¹³ |
| 节点、分区、全域单步热量差绝对值 | 1.953×10⁻¹⁵、1.699×10⁻¹⁴、1.694×10⁻¹⁴ | 各 <10⁻¹² |
| 累计热量差绝对值 | 2.973×10⁻¹³ | <10⁻¹¹ |

[选择测试](../tests/selector_tests.cpp)共 45 组等价验证和 3 组超限保护，含空轴、弱加密、定温消元、交换两轴和打平判据两侧。[独立稠密求解](../tests/implicit_reference.py)在 $10^{-12}$ 容差下核对 13 法 × 325 个标准结果，另做 36 次转置相关对照和 12 次 9×4 强链及转置对照，共 4,273 次。标准结果最大温差 2.91×10⁻¹¹，强链最大温差 1.034×10⁻¹²，均低于 2×10⁻¹⁰。

[多材料收支](../evidence/cost/balance.csv)另在 $10^{-15}$ 容差下用 13 法跑绝热、带源绝热、NRRN、DRNR、DNDR，各 200 步，合计 13,000 步。全方法单步全域、累计差分别小于 3.66×10⁻¹⁴、9.17×10⁻¹³。小材料网格主要覆盖分块回退，强链另由专用稠密对照与五法扫线实验覆盖。OpenMP 与 MPI 仅跑已有回归，本轮未实现并行隐式法。

## 独立复现

在 Heat2D 根目录用 Bash 执行。普通回放仅需 Python 3.9+ 标准库。`cost` 是五法扫线专用基准，要求能触发扫线，轮数取 10 的倍数，0 表示仅做审计和预热。材料入口可以接受任何原支持的布局，包括不触发扫线的情况。

```bash
b=build-cost
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 10
ctest --test-dir "$b" --no-tests=error --output-on-failure -j 5
"$b/heat2d_material" implicit examples/two_layer.csv 10 0.04 D:100 D:20 N:0 N:0 \
  1e-13 2000 sweep-cost > "$b/material-cost.csv"
"$b/heat2d_direction" cost triple 28 28 32 16 32 .003 1e-13 0 > "$b/quick.csv"
python3 -B scripts/cost_calibrate.py
python3 -B scripts/cost_report.py --data evidence/cost
python3 -B scripts/cost_repeat.py --data evidence/cost
python3 -B scripts/cost_pairs.py --data evidence/cost --out "$b/check-pairs.csv"
cmp "$b/check-pairs.csv" evidence/cost/pairs.csv
```

重新计时选一颗可用且空闲的逻辑 CPU。固定单核，全部批次沿用相同编号。新建目录避免覆盖已存证据。独立谱解和绘图在本机使用 NumPy 2.5.5、Matplotlib 3.11.2 与 Python 3.12.3。

```bash
set -e
PY="$HOME/.venvs/science/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
taskset -pc $$
cpu=8
work=$(mktemp -d "$b/cost.XXXXXX")
d="$work/report"
exe="$b/heat2d_direction"
python3 -B scripts/cost_calibrate.py --exe "$exe" --raw "$work/training" --pilot "$work/pilot.csv"
python3 -B scripts/cost_run.py --exe "$exe" --out "$work/raw" --cpu "$cpu"
"$PY" -B scripts/cost_verify.py --raw "$work/raw" --out "$d"
"$PY" -B scripts/cost_repeat.py --cpu "$cpu" --exe "$exe" \
  --reference "$work/raw" --raw "$work/repeat" --data "$d"
python3 -B scripts/cost_pairs.py --data "$d" --out "$d/pairs.csv"
"$PY" -B scripts/cost_plot.py --data "$d/summary.csv" --out "$d/comparison.png"
python3 -B tests/implicit_reference.py "$b/heat2d_material"
for m in none jacobi line-x line-y line-add line-xyx line-yxy block-xy block-auto block-var adaptive-v1 adaptive sweep-cost
do
  "$b/material_balance" implicit "$m" > "$work/$m.csv"
done
python3 -B - "$work" <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, 'scripts')
from pair_report import VAR_METHODS, read, table
w = Path(sys.argv[1])
rows = [dict(method=m, **r) for m in (*VAR_METHODS, "adaptive-v1", "adaptive", "sweep-cost")
        for r in read(w/(m+'.csv'))]
(w/'report'/'balance.csv').write_text(table(rows))
PY
```

`cost_calibrate.py` 重跑只重建预试的迭代特征，单位成本仍取仓库内历史计时。换机器时须提供本机的固定法计时并重新标定，不能把随附常数当作跨平台保证。新计时不要求和存档逐字相同。相同二进制、相同输入复测要求两层场、逐步历史及预测完全一致。其他编译器优先核对精度与守恒阈值。完整的串行、无 Python、ASan + UBSan 和 OpenMP + MPI 配置见[工程回归](variable.md#工程回归)，本轮结果见[验证日志](../evidence/cost/validation.log)。
