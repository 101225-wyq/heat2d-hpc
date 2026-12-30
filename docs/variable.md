# 每轴三个节点能否改善连续强加密的收敛

**H115～H116 · 2026-12-29 · `ef0df67`**　串行 Backward Euler / PCG 增加 `block-var`。两条连续的强连接共用一个节点，三个节点恰好能同时处理两条连接。七组包含连续两段加密且没有第三段的测试中，新方法的总耗时中位数均为十种方案中最低，相对原自适应分块 `block-auto` 加速 2.46～3.28 倍，140 次同轮比较全部更快。连续三段、单段和均匀网格分别由 `line-yxy`、`block-auto` 和 Jacobi 领先。本轮保留手动选型，默认 Jacobi。

![串行 PCG 在两档区间数下的总迭代与总耗时，图中只比较两种分块和较快的单向线法](../evidence/var/comparison.png)

后续[自动选型实验](selector.md)按强连接的连续长度和分布选择分块或对称扫线，并在新布局上核验选型代价。

## 同一离散下的十种方案

每轴有 $n$ 个区间和 $n+1$ 个节点。两轴中间相邻两段的长度均为 $1/(64n)$，其余区间等分剩余长度。各方法使用相同初温、时间步长、32 个物理步和真实残差门槛。迭代是 32 步的总和。每组正式计时 20 轮，耗时均为 ms。准备包括装配、分配、构造预条件器及分解，已计入总耗时。

| 方法 | 24×24 迭代 | 准备中位 | 总耗时中位 / P90 | 48×48 迭代 | 准备中位 | 总耗时中位 / P90 |
|---|---:|---:|---:|---:|---:|---:|
| none | 2,470 | 0.282 | 133.48 / 149.49 | 3,853 | 1.441 | 825.02 / 924.19 |
| jacobi | 1,961 | 0.287 | 120.58 / 136.27 | 4,140 | 1.422 | 1009.77 / 1136.54 |
| line-x | 1,095 | 0.295 | 92.57 / 104.99 | 1,754 | 1.456 | 638.31 / 691.96 |
| line-y | 480 | 0.295 | 36.69 / 40.85 | 903 | 1.427 | 272.30 / 328.80 |
| line-add | 736 | 0.325 | 80.94 / 91.55 | 1,012 | 1.615 | 440.98 / 492.46 |
| line-xyx | 400 | 0.335 | 69.53 / 78.00 | 640 | 1.669 | 470.80 / 504.81 |
| line-yxy | 398 | 0.325 | 65.15 / 75.25 | 640 | 1.613 | 427.75 / 487.78 |
| block-xy | 1,594 | 0.307 | 97.00 / 110.49 | 3,136 | 1.427 | 724.73 / 859.69 |
| block-auto | 1,594 | 0.305 | 97.86 / 110.48 | 3,136 | 1.518 | 756.74 / 866.42 |
| block-var | 448 | 0.391 | 33.74 / 39.34 | 785 | 1.815 | 235.59 / 274.50 |

- **与原分块比较**　48×48 从每步固定 98 次减到 24～25 次，少迭代 75.0%，总耗时中位数降低 68.9%。准备耗时中位数增加约 0.30 ms。扣掉准备后的平均每次迭代成本从 240.81 升至 297.59 µs，迭代降幅足以抵消这部分成本。该指标用每轮总耗时减准备耗时，取差值中位数再除总迭代数，包含矩阵向量乘、向量操作和残差复核等。
- **与线法比较**　48×48 的两种对称扫线都只需 640 次迭代，其中较快的 `line-yxy` 每次约 665.96 µs，总耗时仍达 427.75 ms。新方法相对较快的单向线法 `line-y` 在 48×48 和 24×24 分别赢 18/20 和 14/20 轮。小网格 33.74 与 36.69 ms 的差距要结合波动看待。
- **作用机制**　24×24 时两轴的短间距编号都是 11 和 12。原方法每轴只能保留其中一条强边，实际保留总热导 1,778.32。新方法把节点 11、12、13 归为一组，每轴保留总热导升至 3,380.40。交叉处形成一个 3×3 节点块，块内九个温度修正量联立求解。详见[原配对](../evidence/var/pairs.csv)和[可变分组](../evidence/var/segments.csv)。

## 移动加密区域和延长强连接

短段编号从 0 开始，表中未标轴时两轴一致。右端布局把左端网格和初温同时旋转 180°。x-two 和 y-two 只互换间距布局，仍按原解析场取样。它们和后文同时转置温度场的数值检验用途不同。加速比为原方法中位数除以新方法中位数。胜数对比同一轮的新旧总耗时，分母为 20。

| n | 布局及短段编号 | 迭代，原 → 新 | 原中位 / P90 | 新中位 / P90 | 加速比 | 新方法胜数 | 十法最快及耗时 |
|---:|---|---:|---:|---:|---:|---:|---|
| 24 | uniform，无 | 480 → 425 | 30.59 / 30.87 | 31.99 / 32.16 | 0.96× | 1 | jacobi 10.80 |
| 24 | inner-odd，11 | 480 → 416 | 34.43 / 36.77 | 35.19 / 37.03 | 0.98× | 3 | block-auto 34.43 |
| 24 | adjacent，11、12 | 1,594 → 448 | 97.86 / 110.48 | 33.74 / 39.34 | 2.90× | 20 | block-var 33.74 |
| 24 | shifted，12、13 | 1,649 → 457 | 100.05 / 117.38 | 33.44 / 38.95 | 2.99× | 20 | block-var 33.44 |
| 24 | left-two，0、1 | 1,826 → 448 | 121.72 / 131.19 | 37.21 / 41.99 | 3.27× | 20 | block-var 37.21 |
| 24 | right-two，22、23 | 1,826 → 448 | 130.55 / 132.59 | 39.82 / 41.83 | 3.28× | 20 | block-var 39.82 |
| 24 | x-two，x 11、12，y 11 | 1,344 → 448 | 81.61 / 85.56 | 33.23 / 34.81 | 2.46× | 20 | block-var 33.23 |
| 24 | y-two，x 11，y 11、12 | 1,472 → 448 | 90.61 / 101.59 | 32.44 / 37.63 | 2.79× | 20 | block-var 32.44 |
| 24 | triple，11～13 | 1,607 → 1,484 | 95.07 / 113.09 | 104.40 / 128.21 | 0.91× | 0 | line-yxy 66.29 |
| 48 | adjacent，23、24 | 3,136 → 785 | 756.74 / 866.42 | 235.59 / 274.50 | 3.21× | 20 | block-var 235.59 |

**三段的反例**　四个连续节点至少要切开一次。实际新旧分组都保留第 11 和 13 条强边，漏掉第 12 条。每轴保留总热导仅从 3,282.41 升至 3,366.58。迭代减少 7.7%，但平均每次成本从 58.96 增到 70.08 µs，准备中位数只多 0.07 ms。总耗时中位数反而增加 9.8%，P90 也上升。此时 `line-yxy` 用 391 次和 66.29 ms，P90 为 77.49 ms。均匀和仅一段加密时，原分块也没有漏掉强边。实际选型还要看每次迭代成本。

[全部 100 行汇总](../evidence/var/summary.csv) · [2,000 次计时](../evidence/var/samples.csv) · [各步迭代与真实残差](../evidence/var/history.csv)。`speedup` 相对 Jacobi，后缀 `_fixed`、`_auto`、`_line` 分别相对固定分块、原自适应分块和本组中位耗时较低的单向线法。排序以总耗时为准。

## 选块、分解与 PCG

先读[矩阵装配](../src/implicit_system.cpp)、[按轴分组](../src/tile_partition.hpp)、[块内求解](../src/variable_tile_preconditioner.hpp)，再看[推进接口](../src/implicit.cpp)。

1. 从已消去定温节点的自由矩阵上三角收集相邻自由节点的面权 $-A_{pq}=\Delta t G_{pq}$，在同一列间或行间求和得到 $w_j$。共同的正数 $\Delta t$ 不影响分组。矩形自由网格采用五点模板，水平连接能否保留只由列组决定，竖直连接只由行组决定。可以沿两轴分别优化，再取笛卡尔积。
2. 对含 $m$ 个节点的一轴，记 $F_i$ 为从第 $i$ 个节点起能保留的最大权重，$F_m=0$。枚举第一段长度 $k$，只加这一段内部的边。单点贡献为零。

$$
F_i=\max_{1\le k\le\min(3,m-i)}
\left(F_{i+k}+\sum_{j=i}^{i+k-2} w_j\right).
$$

从末端向前求值，再从 0 沿记录的段长恢复分组。差值不超过两者较大值的 $32\epsilon_{double}$ 时按近似平局处理，优先减少单点总数，再优先较长首段。扫描 CSR 和轴向动态规划合计时间 $O(\mathrm{nnz}+n_x+n_y)$。每次推进只在准备阶段分组一次。

3. 每块取原矩阵的主子矩阵，保留完整对角元，包含热容量、块外面和相关边界的贡献。块宽 $W$、高 $H$ 各为 1～3。行优先局部编号使半带宽不超过 $W$。带状 $LDL^T$ 分解会产生原模板中为零的填充项，消元时更新整个带内三角区。每个自由节点保存四个 `long double`，包括一个 $D^{-1}$ 元素和最多三个 $L$ 元素。九种尺寸用模板展开，栈内最多九个临时值。每次应用只做前代、对角缩放和回代。
4. 瞬态系统 $A$ 对称正定，非空主子矩阵也正定。各块不重叠且覆盖全部自由节点，因而块逆的直和正定。固定步长、边界和材料下，32 步及每次 PCG 迭代复用同一预条件器。跨块通量仍在完整矩阵和热量审计中计算。此实现针对矩形自由节点集合，未处理任意内部孔洞。

### 怎样独立核对选块

[小网格穷举](../tests/variable_tile_tests.cpp)枚举所有合法切分，逐列检查块矩阵乘以预条件修正是否恢复单位向量。八组算例覆盖九种形状、定温消元、材料跳变、近似平局、单行、单列和单点。[失败保护](../tests/implicit_tests.cpp)单独检查 3×3 全部自由时一个块可在一次迭代内收敛。另用 4×3 多块情形触发迭代上限，确认两个缓冲区与历史记录均未被污染。

正式算例均质、横截面为 1，每条切线总热导为 $1/d_j$。令 $s_j=1$ 表示第 $j$ 条边保留在组内。每轴最多三节点，任意三条连续边满足 $s_j+s_{j+1}+s_{j+2}\le 2$。把变量放宽到 $[0,1]$，最大化 $\sum_j s_j/d_j$ 得到合法分组可达值的上界。[独立核验](../scripts/pair_verify.py)用 SciPy 的 `linprog(method="highs")` 求解。20 个轴向分组的权重全部达到上界，相对容差 $10^{-12}$，允许平局时分组不同。原两节点方案另以指派问题核验。可对照 SciPy 1.18.1 的[约束接口](https://github.com/scipy/scipy/blob/v1.18.1/scipy/optimize/_linprog.py#L178-L221)与[矩阵转换](https://github.com/scipy/scipy/blob/v1.18.1/scipy/optimize/_linprog_highs.py#L305-L321)。仅在离线验证使用 [BSD-3-Clause 库](https://github.com/scipy/scipy/blob/v1.18.1/LICENSE.txt)，没有复制上游代码。

## 数值正确性与热量收支

采用[解析解](dual.md#怎样保证同精度)和[相同的热量审计](../tools/accuracy_case.hpp)。单位方形，四壁绝热，导热系数和体积热容均为 1，均匀体热源 0.25，初温由常数和三个余弦模态组成。终点 $1/64$，$\Delta t=1/2048$。同一网格十法终点最大误差的极差低于 $1.013\times10^{-11}$。不同网格的离散误差不同，加速比仅在组内计算。

| 主算例检查项 | 十法峰值约 | 仅 block-var 峰值约 | 限值 |
|---|---:|---:|---:|
| 连续解终点最大温差 | 0.00299776 | 0.00299776 | 0.003 |
| 重算真实相对残差 | 9.9923×10⁻¹⁴ | 9.9859×10⁻¹⁴ | 10⁻¹³ |
| 两层与独立离散解温差 | 3.83×10⁻¹¹ | 3.70×10⁻¹¹ | 10⁻⁹ |
| 两层与无预条件解温差 | 6.60×10⁻¹² | 2.94×10⁻¹² | 10⁻⁹ |
| 两层转置温差 | 4.56×10⁻¹³ | 1.78×10⁻¹⁵ | 10⁻⁹ |
| 两层逆旋转温差 | 4.31×10⁻¹² | 3.88×10⁻¹² | 10⁻⁹ |
| 单步节点热量差 | 3.27×10⁻¹⁵ | 1.54×10⁻¹⁵ | 10⁻¹² |
| 单步半域热量差 | 2.36×10⁻¹⁴ | 1.14×10⁻¹⁴ | 10⁻¹² |
| 单步全域热量差 | 4.70×10⁻¹⁴ | 1.14×10⁻¹⁴ | 10⁻¹² |
| 累计全域热量差 | 8.84×10⁻¹³ | 3.26×10⁻¹³ | 10⁻¹¹ |

- **主试验**　每步最多 2,000 次 PCG，收敛时重新计算 $b-Au$。正式计时前逐步审计原向和转置各 3,200 步，转置时交换网格、初温与线法方向。用新层温度独立积分每个面的通量，对相邻控制体一加一减，检查节点、左右与上下半域和全域。累计量独立计算 $H^n-H^0-0.25t_n$，终点应增热 0.00390625。表中收支峰值取原向。用[一维质量加权模态分解](../scripts/accuracy_modes.py)重建第 31 和 32 步全场，另将 right-two 逆旋转后对照 left-two。其他布局的 `rotation_delta` 填零。最大连续解误差出现在 triple，接近预算，修改时间步或加密强度后要重新验证。
- **独立线性系统**　[稠密直接解](../tests/implicit_reference.py)按 81 种 D/N/R 边界组合、每组四个状态和另一个零右端对照十种方法，共 3,250 次。相对容差 $10^{-12}$，最大温差 $2.91\times10^{-11}$，新方法 $7.34\times10^{-12}$ 以内，均低于 $2\times10^{-10}$。另检六对异质材料转置和 [60 次首步修正](../tests/dual_action.py)。首步用 0.99 容差和一次迭代上限辨别预条件作用，只用于这个诊断。
- **多材料和非零边界**　[独立热量表](../evidence/var/balance.csv)对十法各测绝热、绝热加热源、NRRN、DRNR、DNDR，每组 200 步，容差 $10^{-15}$。包含内部界面和维持定温所需的外部热量。10,000 步中最大单步全域热量差 $3.66\times10^{-14}$ 以内，最大累计差 $9.17\times10^{-13}$ 以内，新方法最大累计差 $5.22\times10^{-13}$ 以内。逐步重启与批量推进的两层温度完全一致。

## 计时与复现

WSL2 Ubuntu 24.04，AMD Ryzen 9 8945HX，GCC 13.3，单进程单线程绑定逻辑 CPU 8，未锁频。[基准入口](../tools/direction_bench.cpp)用 `steady_clock` 包住 `advance_implicit`，包括准备、32 步推进和临时对象析构。初温复制、独立审计、结果核对和 I/O 均在外部。计时后要求两层温度、总迭代和最大真实残差与对应审计完全一致。

每种方法预热一次。随后进行两组十轮 [Williams 平衡轮换](../tools/accuracy_measure.hpp)，每种方法在每个位置出现两次，每种轮内有序相邻组合出现两次。中位数取第 10 和 11 个样本的平均，P90 用第 18 个。这里只做了一个批次，不排除宿主机负载与频率影响。OpenMP 与 MPI 属于已有工程的回归范围，本轮没有测并行 PCG。

### 快速核验

从仓库根目录执行。常规测试只需 Python 3.9+ 标准库。原有四、八、九种方法的入口均保留。`var` 后依次指定布局、x 和 y 区间数、两轴压缩倍数、时间步数、误差预算、相对残差容差、正式轮数。0 只做审计与预热，其余取 10 的倍数。两层材料小例应报告 12 个自由度、46 个非零元、总迭代 30 次和单步峰值 3 次。

```bash
b=build-var
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j5
ctest --test-dir "$b" --no-tests=error --output-on-failure -j5
"$b/heat2d_material" implicit examples/two_layer.csv 10 0.04 D:100 D:20 N:0 N:0 \
  1e-13 2000 block-var > "$b/two-layer-var.csv"
"$b/heat2d_direction" var adjacent 24 24 64 64 32 .003 1e-13 0 > "$b/quick-var.csv"
"$b/material_balance" implicit block-var
python3 -B scripts/pair_report.py --var --data evidence/var
python3 -B tests/var_records.py
```

### 重新测量与独立重建

本机科学计算环境为 Python 3.12.3、NumPy 2.5.5、SciPy 1.18.1、Matplotlib 3.11.2。先用 `taskset -pc $$` 确认当前可用 CPU，必要时替换 8。保留每次新建的目录，里面含原始两层场、逐步历史和分组。计时结果会随机器状态变化，独立重建与汇总应当通过。

```bash
PY="$HOME/.venvs/science/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d "$b/var.XXXXXX")
python3 -B scripts/pair_run.py --var --cpu 8 --exe "$b/heat2d_direction" --out "$work/raw"
"$PY" -B scripts/pair_verify.py --var --raw "$work/raw" --out "$work/report"
python3 -B scripts/pair_report.py --var --data "$work/report"
"$PY" -B scripts/var_plot.py --data "$work/report/summary.csv" --out "$work/report/comparison.png"
python3 -B tests/dual_action.py "$b/heat2d_material"
python3 -B tests/implicit_reference.py "$b/heat2d_material"
for m in none jacobi line-x line-y line-add line-xyx line-yxy block-xy block-auto block-var
do
  "$b/material_balance" implicit "$m" > "$work/$m.csv" || exit 1
done
python3 -B - "$work" <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, 'scripts')
from pair_report import VAR_METHODS, read, table
w = Path(sys.argv[1])
rows = [dict(method=m, **r) for m in VAR_METHODS for r in read(w/(m+'.csv'))]
(w/'report'/'balance.csv').write_text(table(rows))
PY
```

### 工程回归

以下命令使用独立构建目录。第一组需要 OpenMP 和 MPI，第二组检查不依赖 Python 的路径，第三组启用 AddressSanitizer 和 UndefinedBehaviorSanitizer。当前环境分别通过 269、51 和 61 项。并行度可按可用核心数调小。

```bash
strict='-Wall -Wextra -Wpedantic -Werror'
cmake -S . -B "$b/par" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DCMAKE_CXX_FLAGS="$strict -ffp-contract=off"
cmake --build "$b/par" -j10
ctest --test-dir "$b/par" -j22 --no-tests=error --output-on-failure

cmake -S . -B "$b/nopy" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_DISABLE_FIND_PACKAGE_Python3=TRUE -DCMAKE_CXX_FLAGS="$strict -ffp-contract=off"
cmake --build "$b/nopy" -j4
ctest --test-dir "$b/nopy" -j4 --no-tests=error --output-on-failure

cmake -S . -B "$b/san" -G Ninja -DCMAKE_BUILD_TYPE=Debug \
  -DHEAT2D_NONUNIFORM_PACKED=OFF -DCMAKE_CXX_FLAGS="$strict" \
  -DCMAKE_CXX_FLAGS_DEBUG='-Og -g -ffp-contract=off -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -fno-pie' \
  -DCMAKE_EXE_LINKER_FLAGS='-no-pie'
cmake --build "$b/san" -j5
ASAN_OPTIONS=detect_leaks=1 ctest --test-dir "$b/san" -j4 --no-tests=error --output-on-failure
```

[验证日志](../evidence/var/validation.log)记录干净构建、测试和回放。当前可执行文件与干净构建的字节一致，使用同一批原始记录重新生成的汇总、分组、逐步历史、样本、图和十法收支表均通过核对。[异常记录测试](../tests/var_records.py)覆盖超长分组、非法权重、缺轮、残差历史、热量超限等。下一步可用独立网格检验一种选型规则，依据强边连续长度在原分块、新分块和对称扫线中选择，并把选择成本计入总耗时。
