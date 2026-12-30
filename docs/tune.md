# 分开设置分块与扫线阈值，能否修复 4 倍加密误选

**H119～H120 · 2026-12-29 · `450a26b`**　串行后向 Euler / PCG，默认 Jacobi。现在 `adaptive` 使用双阈值，`adaptive-v1` 保留原规则。原 28×28 区间、两轴偏心连续两段、压缩 4 倍的 weak-pair 从 **848 降至 512 次迭代**。总耗时中位数从 **73.52 降至 52.15 ms**，P90 从 83.41 降至 61.15 ms，28 轮每轮更快。新版与直接指定 `block-var` 的两层温度和迭代历史完全一致。

- **阈值改进有实测支持。** 6 组包含连续两段的 4 倍算例全部选中最快固定候选，98 轮赢 97 轮。各组总耗时中位数相加从 455.33 降到 323.64 ms，节省 28.9%。把第七组完全分散的短段也纳入，合计节省 26.4%。
- **首扫方向仍需谨慎。** 七组触发扫线，三组方向改变。主批次这三组中位数之和从 369.58 增至 375.88 ms。新规则适合验证连续强连接对方向的影响，尚无稳定的扫线提速证据。
- **独立布局**　两组已知问题用于回归，其他 16 组在正式测量前确定。新旧规则分别有 12/16 和 6/16 组选中最快固定候选。按各组各运行一次的口径，迭代合计从 10,662 减至 8,072，中位耗时合计从 1,568.56 降至 1,385.28 ms，节省 11.7%。这些合计只适用于本批布局的权重。

![各组新旧选择、总迭代、选择开销与总耗时中位数](../evidence/tune/comparison.png)

后续[首扫成本实验](cost.md)保留本页的 `adaptive`，新增 `sweep-cost`。两批对照检验本页换向后退步的问题。

## 从面热导到固定的 PCG 预条件器

[自由矩阵](../src/implicit_system.cpp)为 $A=M+\Delta t K$。将上三角相邻自由节点间的 $-A_{ij}=\Delta t G_{ij}$ 按轴向切线求和，用各轴较低中位数 $m$ 归一化为 $q_i=w_i/m$。材料跳变会改变切线权重。消元后的定温节点不再参与统计，Robin 热损失仍在对角元里。没有自由切线的方向按零计数。见[判据实现](../src/preconditioner_selection.hpp)和[调用位置](../src/implicit.cpp)。

**为何原规则漏掉 4 倍加密**　均质、单位横截面时总热导正比于间距的倒数。每轴有 $n$ 个区间，其中 $k$ 个短段长 $1/(nr)$，其余平分余长。当普通段超过半数时，短段相对普通段的热导比为

$$
q=\frac{nr-k}{n-k}.
$$

$n=28,k=2,r=4$ 时 $q=110/26\approx4.23$，低于原规则的 8 倍阈值。两条连续强边共用的三个节点被拆开。新规则用两个门槛分别判断。

| 判据 | V1 | 新版 |
|---|---|---|
| 分块 | 以 $q_i\ge 8$ 判断 | 以 $q_i\ge 2$ 判断。未触发扫线时，若两轴中最长连续段恰有两条边，选 `block-var`，其余选 `block-auto` |
| 触发对称扫线 | 任一方向至少三条相邻边达到 8 倍 | 保持 8 倍，避免长弱段过早采用三次线求解 |
| 首扫方向 | 先比最长强段，再比强边总数，平局取 y | 先比 8 倍连续段长度。等长时比较最强连续三条边的瓶颈值，不用远处孤立边破平局 |

每个轴向的瓶颈值 $B=\max_i\min(q_i,q_{i+1},q_{i+2})$。仅在两轴最长 8 倍强段等长且至少为 3 时使用。若 $B_x>1.125B_y$ 选 `line-xyx`，否则选 `line-yxy`。12.5% 的偏置是一项针对本机行优先实现的试验假设。上一轮 x-extra 中 x 首扫每次迭代比 y 首扫贵约 8.8%，但面热导之比并不等于耗时比。实际效果仍需单独验证。比较中恰好等于 1.125 时取 y。

[预试验](../evidence/tune/pilot.csv)先用上一轮二进制在 CPU 8 上跑 12 组，每组六法各 6 轮。28×28 off-pair 在 2、3、4 倍下，三节点块均为 512 次，两节点块分别为 642、768、848 次。连续三段 triple 在 4 倍下两节点块较快，8、16 倍下 y 首扫较快。故两种门槛分离，保留弱长段回退路径。这些数据仅供提出规则，未合并到正式测量。两轴短段大面积覆盖、强度接近阈值或热容量主导时，轴向中位数可能不能代表局部耦合。

**数值约束**　只在装配后选择一次，复用切线权重和所选方法的因子。分块使用对称正定主子块，扫线使用对称顺序，原矩阵和右端不变。每次推进中没有动态更换 PCG 算子。统计只在原来的 CSR 扫描后追加每轴一次线性遍历。若需要回退，可直接指定 `adaptive-v1` 或某个固定方法。

**源码对照**　[hypre v2.32.0 的 BoomerAMG](https://github.com/hypre-space/hypre/blob/v2.32.0/src/parcsr_ls/par_strength.c#L307-L341)逐行计算尺度，并带有行和过滤，再按[阈值](https://github.com/hypre-space/hypre/blob/v2.32.0/src/parcsr_ls/par_strength.c#L431-L456)识别连接。这里需要保留切线在轴上的顺序，使用不同的参照量，数值阈值不能直接移植。仅阅读 [Apache-2.0 或 MIT 许可源码](https://github.com/hypre-space/hypre/blob/v2.32.0/src/parcsr_ls/par_strength.c#L1-L6)，没有引入 hypre 依赖或复制代码。

## 同精度实测

每轴区间数为 $n$，节点数为 $n+1$。倍率栏不同时按 x/y 写。表中箭头为 V1 → 新版，迭代数是 32 个物理步的总和，选择为完整选择中位数，单位 µs，总耗时为 ms。胜数按同一轮总耗时比较。前两行为已知布局，此后均为独立布局或倍率组合。

| n 与布局 | 倍率 | 选择结果 | 迭代 | 选择 µs | 总耗时中位 | 总耗时 P90 | 新版胜数 |
|---|---|---|---:|---:|---:|---:|---:|
| 28 weak-pair | 4 | block-auto → block-var | 848 → 512 | 17.72 → 17.84 | 73.52 → 52.15 | 83.41 → 61.15 | 28/28 |
| 28 x-extra | 64 | line-xyx → line-yxy | 512 → 523 | 17.99 → 17.84 | 130.69 → 132.34 | 155.68 → 157.00 | 18/28 |
| 28 shifted | 4 | block-auto → block-var | 835 → 480 | 16.64 → 16.88 | 70.61 → 48.78 | 80.75 → 56.81 | 14/14 |
| 28 x-two | 4 | block-auto → block-var | 762 → 480 | 16.70 → 16.88 | 63.35 → 48.51 | 77.74 → 60.13 | 14/14 |
| 28 y-two | 4 | block-auto → block-var | 781 → 480 | 16.38 → 16.60 | 62.85 → 46.87 | 74.48 → 50.23 | 14/14 |
| 28 two-pairs | 4 | block-auto → block-var | 833 → 480 | 16.50 → 16.74 | 73.34 → 50.92 | 86.53 → 54.09 | 14/14 |
| 28 scattered | 4 | block-auto（同） | 572 → 572 | 16.49 → 16.94 | 48.51 → 47.28 | 54.76 → 53.41 | 7/14 |
| 32 off-pair | 2 | block-auto → block-var | 711 → 544 | 19.75 → 19.91 | 74.55 → 67.89 | 86.87 → 76.23 | 13/14 |
| 32 off-pair | 3 | block-auto → block-var | 832 → 552 | 22.11 → 22.01 | 97.32 → 77.88 | 108.23 → 102.05 | 11/14 |
| 32 off-pair | 4 | block-auto → block-var | 928 → 564 | 20.57 → 21.17 | 111.65 → 76.41 | 144.14 → 99.72 | 13/14 |
| 32 off-pair | 6 | block-auto → block-var | 1090 → 576 | 20.83 → 21.16 | 120.87 → 76.51 | 144.71 → 94.98 | 14/14 |
| 32 off-pair | 8 | block-var（同） | 576 → 576 | 20.87 → 20.92 | 73.74 → 73.61 | 77.28 → 76.39 | 8/14 |
| 28 y-extra | 32 | line-yxy（同） | 480 → 480 | 17.36 → 17.90 | 140.60 → 139.07 | 155.90 → 159.87 | 6/14 |
| 32 x-extra | 16 | line-xyx → line-yxy | 480 → 512 | 22.48 → 24.57 | 145.91 → 151.45 | 214.98 → 200.26 | 4/14 |
| 28 triple | 32/16 | line-yxy → line-xyx | 416 → 410 | 17.46 → 17.52 | 92.97 → 92.10 | 109.94 → 105.45 | 3/14 |
| 28 triple | 16/32 | line-yxy（同） | 406 → 406 | 16.97 → 17.16 | 87.03 → 86.17 | 106.18 → 97.55 | 6/14 |
| 32 x-chain | 64 | line-xyx（同） | 480 → 480 | 21.60 → 21.90 | 154.04 → 153.43 | 166.32 → 174.10 | 8/14 |
| 32 y-chain | 64 | line-yxy（同） | 480 → 480 | 20.36 → 20.61 | 151.21 → 148.41 | 165.72 → 166.28 | 7/14 |

- [布局定义](../tools/pair_layout.hpp)使用从零开始的短段编号。设 $a=n/4$，$b=n-1-a$。off-pair 与 weak-pair 在 x 取 $a,a+1$，在 y 取 $b-1,b$。shifted 从中点向右取两段。x-two 或 y-two 仅在相应轴有相邻两段，另一个轴只有一段。two-pairs 在两轴各取两对，scattered 取 $a,b$ 两条分散边。
- x-chain 或 y-chain 在一轴从 $a$ 起连取三段，另一轴取两条分散边。x-extra、y-extra 两轴均从 $a$ 起连取三段，只在指定轴增加一条孤立边 $b$。triple 两轴各取中央三段，分别交换加密倍率。固定候选和两种自动选择器用相同的温度场，未把旋转不同的初值当作等价问题。
- `selection_ns` 覆盖切线提取和判据，`decision_ns` 是其中判据执行部分。二者已计入准备和总耗时，不重复相加。18 个布局各自的选择中位数再取中位数，V1 与新版为 17.85 和 17.87 µs，其中判据为 2.91 和 3.12 µs。新版完整选择占各组总中位数的 0.013%～0.036%。弱加密改善来自少做迭代。
- [七法完整汇总](../evidence/tune/summary.csv)中的 `speedup` 和 `wins` 以 V1 为基准，`paired_delta_ms` 是同轮相减后再取中位数。`best_fixed` 比较四种固定候选的总耗时中位数，排除无预条件基准。正式试验共 [1,960 次](../evidence/tune/samples.csv)。不同类别的开销应按同组对比。

## 首扫方向的单独核验

主批次中，28×28 的 x-extra 从 512 增至 523 次。新版在 28 轮中赢了 18 轮，配对差中位数为 −3.65 ms，但两组中位数之差为 +1.65 ms。32×32 的 x-extra 换向后多 32 次，虽然 P90 下降，中位耗时上升。28×28 的 triple 在 x/y 分别压缩 32/16 倍时，少迭代 6 次却只赢 3/14 轮。仅凭迭代下降或单批中位数，很难认定首扫方向更好。

在主批次结束后，选择全部三个发生换向的算例，按相反顺序分进程重新启动，每组再跑完整 14 轮。复测期间没有运行本项目的编译和回归。复测核验每组两层温度与逐步历史，计时另存于[复测记录](../evidence/tune/repeat.csv)，不并入正式结果。

| 复测布局与倍率 | V1 中位 ms | 新版中位 ms | 新版胜数 | 同轮差中位 ms |
|---|---:|---:|---:|---:|
| 28 triple 32/16 | 102.58 | 111.97 | 1/14 | +4.95 |
| 32 x-extra 16/16 | 155.75 | 156.93 | 8/14 | −0.56 |
| 28 x-extra 64/64 | 135.66 | 128.43 | 10/14 | −2.93 |

原 64 倍 x-extra 的两批配对差中位数均为负，合计赢 28/42 轮。16 倍 x-extra 两批合计只赢 12/28 轮。32/16 倍 triple 手动固定 y 首扫更值得优先测试，新版选 x 首扫仅赢 4/28 轮，复测中位耗时高 9.2%。若反复运行这个算例，在材料 CLI 末尾指定 `line-yxy` 或在 C++ 选择 `Preconditioner::line_yxy` 即可固定方向。`adaptive-v1` 会同时恢复旧分块阈值。此次没有根据复测结果改写判据。后续需把首扫方向实测单次成本和预计迭代降幅一起考虑，再用新算例检验。

## 数值验证与热量核算

正式测试仍用[三模态余弦解析解](dual.md#怎样保证同精度)，单位方形、四壁绝热，导热系数和体积热容均为 1，体热源 0.25。步长 $1/2048$，32 步到 $1/64$，理论增热 0.00390625。各组所有方法的初温、终点、网格和 PCG 容差完全相同，每步至多 2,000 次迭代，退出前重算真实残差 $b-Au$。同组终点温度最大误差的极差低于 $1.99\times10^{-12}$。

| 主批次指标 | 七法峰值约 | 新版峰值约 | 上限 |
|---|---:|---:|---:|
| 连续解终点最大温差 | 0.00276267 | 0.00276267 | 0.003 |
| 真实相对残差 | 9.9997×10⁻¹⁴ | 9.9307×10⁻¹⁴ | 10⁻¹³ |
| 两层独立离散解最大温差 | 1.33×10⁻¹¹ | 1.29×10⁻¹¹ | 10⁻⁹ |
| 两层转置最大温差 | 2.70×10⁻¹² | 2.70×10⁻¹² | 10⁻⁹ |
| 单步节点热量差 | 1.57×10⁻¹⁵ | 1.40×10⁻¹⁵ | 10⁻¹² |
| 单步半域热量差 | 1.47×10⁻¹⁴ | 1.33×10⁻¹⁴ | 10⁻¹² |
| 单步全域热量差 | 2.29×10⁻¹⁴ | 1.78×10⁻¹⁴ | 10⁻¹² |
| 全域累计热量差 | 4.56×10⁻¹³ | 4.11×10⁻¹³ | 10⁻¹¹ |

1. [独立重建](../scripts/tune_verify.py)根据网格间距重建质量加权的一维谱，计算第 31、32 步。两版结果都与各自手工固定候选的两层温度场、[每步迭代数和真实残差](../evidence/tune/history.csv)完全一致。[回放脚本](../scripts/tune_report.py)独立用切线长度和连续段重新预测方向。
2. [控制体核算](../tools/accuracy_case.hpp)用新层计算面通量，分别验证每个节点、左右和上下半域以及全域，累计单独计算 $H^n-H^0-0.25t_n$。原向和转置分别审计 4,032 步。表中热量差取原向。转置同时交换几何和初温，固定扫线交换方向，自动方法依据转置矩阵重新判断。
3. [单元测试](../tests/selector_tests.cpp)覆盖 32 个判据和两次超限保护，包括临界等号、孤立强边、异质材料、定温消元和单节点。[稠密直接求解](../tests/implicit_reference.py)按 12 法 ×（81 种 D/N/R 组合 × 4 个状态 + 零右端）核验 3,900 次，另做 8 对转置。相对容差 $10^{-12}$，最大温差约 $2.91\times10^{-11}$，低于 $2\times10^{-10}$。
4. [多材料热量表](../evidence/tune/balance.csv)在 $10^{-15}$ 容差下检查绝热、绝热加热源、NRRN、DRNR、DNDR。计入异质界面、正负热源及定温所需热量。12 法各 5 组 200 步，合计 12,000 步。最大累计热量差低于 $9.17\times10^{-13}$，新版低于 $5.22\times10^{-13}$。逐步重启与批量推进的两个温度层完全一致。

## 复现

WSL2 Ubuntu 24.04，Ryzen 9 8945HX，GCC 13.3，单进程单线程绑定逻辑 CPU 8，未锁频。使用 `steady_clock` 计量一次完整的 `advance_implicit`，包含矩阵装配、选型、分解、迭代及临时对象析构。独立审计、初温复制、核对和输出在计时外。每法预热一次，随后按 [Williams 轮换](../tools/accuracy_measure.hpp)执行。七法为奇数，七轮循环移位加七轮逆序构成一组，每个位置和有序相邻组合出现两次。14、28 轮的 P90 分别取升序第 13、26 个样本。每个计时样本必须与其审计的两层场、选型信息、迭代总数和最大真实残差完全一致。

### 构建和快速回放

从仓库根目录执行。`tune` 之后依次为布局、x/y 区间数、x/y 压缩倍数、步数、温差上限、容差和轮数。0 仅做审计和预热，非零轮数须为 14 的倍数。六法 `select` 使用新版，`select-v1` 保持[历史六法](selector.md)的标签和选型。C++ 指定 `Preconditioner::adaptive` 或 `Preconditioner::adaptive_v1`，从 `ImplicitReport` 读取 `chosen`、分块阈值对应的 `strong_x`、`strong_y`、`run_x`、`run_y`、扫线阈值对应的 `sweep_x`、`sweep_y` 及计时。

```bash
b=build-tune
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j5
ctest --test-dir "$b" --no-tests=error --output-on-failure -j5
"$b/heat2d_direction" tune weak-pair 28 28 4 4 32 .003 1e-13 0
"$b/heat2d_material" implicit examples/two_layer.csv 10 0.04 D:100 D:20 N:0 N:0 \
  1e-13 2000 adaptive > "$b/selected.csv"
python3 -B scripts/tune_report.py --data evidence/tune
python3 -B scripts/tune_repeat.py --data evidence/tune
python3 -B tests/tune_records.py
```

### 重跑两批并重建热量表

常规回放只需 Python 3.9+ 标准库。独立重建和绘图使用 Python 3.12.3、NumPy 2.5.5 与 Matplotlib 3.11.2。先运行 `taskset -pc $$` 核对本机可用 CPU，再替换下面的编号。复测使用同一可执行文件、CPU 和新生成的主批次目录。

```bash
PY="$HOME/.venvs/science/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d "$b/tune.XXXXXX")
python3 -B scripts/tune_run.py --exe "$b/heat2d_direction" --out "$work/raw" --cpu 8
"$PY" -B scripts/tune_verify.py --raw "$work/raw" --out "$work/report"
"$PY" -B scripts/tune_plot.py --data "$work/report/summary.csv" --out "$work/report/comparison.png"
"$PY" -B scripts/tune_repeat.py --cpu 8 --exe "$b/heat2d_direction" \
  --reference "$work/raw" --raw "$work/repeat" --data "$work/report"
python3 -B tests/implicit_reference.py "$b/heat2d_material"
for m in none jacobi line-x line-y line-add line-xyx line-yxy block-xy block-auto block-var adaptive-v1 adaptive
do
  "$b/material_balance" implicit "$m" > "$work/$m.csv" || exit 1
done
python3 -B - "$work" <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, 'scripts')
from pair_report import VAR_METHODS, read, table
w = Path(sys.argv[1])
rows = [dict(method=m, **r) for m in (*VAR_METHODS, "adaptive-v1", "adaptive")
        for r in read(w/(m+'.csv'))]
(w/'report'/'balance.csv').write_text(table(rows))
PY
```

要复查预试验，取 `pilot.csv` 每组的 layout、nx、ny、rx、ry，使用 `select-v1`、32 步、0.003、1e-13 和 6 轮。原预试验的可执行文件来自 `815b080`。新建的正式批次只使用同一份新二进制。[工程回归命令](variable.md#工程回归)沿用相同配置，设置本页的 `b`。见[干净构建与数据复核](../evidence/tune/validation.log)。OpenMP 和 MPI 只做既有功能回归。本次性能数据只代表这台机器的串行 PCG。
