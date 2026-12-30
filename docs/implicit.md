# 后向 Euler 隐式推进与稀疏线性求解

**H105～H106 · 2026-12-29**　[串行材料场](material.md)现在可以用同一份 CSV 分别做显式与隐式推进。`d1a6793` 建立稀疏基线，`3e0020c` 修正小热源下的停滞。以下都是合成算例。静态标量物性、体积源、直角非均匀网格和四边独立 D/N/R 条件沿用原定义。隐式路径只支持串行，尚未实现温度相关物性、非线性迭代和自适应步长。

**步长选择取决于允许的温度误差。** 正弦模态算例用显式步长上限的 64 倍推进，解保持有界，但终值振幅高估约 0.050。步长缩小 64 倍后，高估量降到 0.000864。两次计算中线性方程的相对残差都小于 $10^{-12}$。

![同一网格的终值和时间收敛阶](../evidence/implicit/verification.png)

## 运行一个双层算例

在项目根目录使用 Bash、CMake 3.22+、Ninja 和 C++17。Python 3.9+ 标准库用于稠密直接求解对照、收敛性测试和 CSV 检查。图表额外使用 NumPy、Matplotlib 和中文字体。

```bash
set -euo pipefail
b=build-implicit
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 6
ctest --test-dir "$b" -R '^(implicit|material)_' --no-tests=error --output-on-failure
exe="$b/heat2d_material"
bc=(D:100 D:20 N:0 N:0)
"$exe" limit examples/two_layer.csv "${bc[@]}"
"$exe" implicit examples/two_layer.csv 10 0.04 "${bc[@]}" > "$b/ten.csv"
head -7 "$b/ten.csv"
```

[样例](../examples/two_layer.csv)含 6×3 个节点，左、右两壁温度分别为 100、20，上下绝热。`limit` 给出显式单调性上限 0.00376923。隐式步长 0.04，终止时刻 0.4。底边从左到右约为 100、70.5784、44.7781、30.9395、25.4718、20。两种方法的输出都能作为下一段的输入。

[命令行](../src/material_cli.cpp)接受 `implicit FILE steps dt L R B T [rtol max_iterations [none|jacobi|line-x|line-y|line-add|line-xyx|line-yxy|block-xy|block-auto|block-var|adaptive|adaptive-v1|sweep-cost|sweep-geometry|sweep-transient]]`。容差和每步迭代上限成对传入，随后可指定[单向线预条件](direction.md)、[双向组合](dual.md)、[自适应分块](pair.md)、[可变块长](variable.md)或[自动选型](tune.md)。`sweep-cost` 根据[迭代降幅与每次成本](cost.md)选择双向扫线的首扫轴。`sweep-geometry` 额外考虑[强连接位置和连续长度](geometry.md)。`sweep-transient` 在临界区引入[时间步和初温](transient.md)。`adaptive-v1` 保留[最初的 8 倍判据](selector.md)。默认采用 Jacobi，相对容差 $10^{-12}$、每步上限 2,000 次。标准输出只包含 CSV。标准错误报告 12 个自由节点、46 个非零元、总迭代 120 次、单步实际峰值 12 次和最大相对残差 $3.81\times10^{-16}$。输出中的 `max_iterations` 是实测峰值。未收敛时程序返回非零状态并给出失败步号，不输出部分温度场。请将结果写到另一个文件，避免 shell 预先清空输入。

## 离散与组装

单位厚度下，节点 $p$ 的控制体积是 $V_p$，体积热容为 $C_p$，质量矩阵对角为 $M_p=C_p V_p$。相邻节点距离 $d_{pq}$，共用面面积 $A_{pq}$，界面取在中点。按两个半间距热阻串联得到

$$
G_{pq}=\frac{A_{pq}}{d_{pq}/(2k_p)+d_{pq}/(2k_q)}=G_{qp}.
$$

以进入控制体为正。$g$ 为外法向温度梯度，Robin 壁面换热系数为 $h$，环境温度为 $T_\infty$。后向 Euler 用新层温度计算传导与对流功率。对每个自由节点有

$$
M_p(T_p^{n+1}-T_p^n)=\Delta t\left[
Q_p V_p + \sum_q G_{pq}(T_q^{n+1}-T_p^{n+1})
+ \sum_N k_p g A + \sum_R hA(T_\infty-T_p^{n+1})\right].
$$

[组装函数](../src/implicit_system.cpp)用压缩稀疏行格式（CSR）保存 $A=M+\Delta t K$，每行至多五个非零元。

| 项目 | 对自由节点方程的贡献 |
|---|---|
| 对角项 | $M_p+\Delta t(\sum_q G_{pq}+\sum_R hA)$，包括通向定温点的热导 |
| 自由邻点 | 非对角元 $-\Delta t G_{pq}$，相邻两行对称 |
| 右端项 | $M_p T_p^n+\Delta t(Q_p V_p+\sum_N k_p g A+\sum_R h A T_\infty+\sum_D G_{pq}T_q^D)$ |
| 角点 | 有定温条件时消去该节点，定温值冲突则拒绝。其余角点对两个外表面分别求和 |

若逐行除以不同的 $M_p$，标准欧氏内积下的对称性通常会丢失。保留能量单位时，对任意非零向量 $v$，每个自由节点贡献正项 $M_p v_p^2$。每条自由节点之间的边另加 $\Delta t G_{pq}(v_p-v_q)^2$，定温邻边和 Robin 边界再加非负对角项。因此 $A$ 对称正定，纯绝热瞬态也可使用共轭梯度法。若舍入后某行对角元不再严格大于非对角绝对值之和，组装会拒绝该步长。

对相同边界和源项的两条解作差。若 $Kv=\lambda Mv$，则 $\lambda\ge0$，每步误差放大因子为 $1/(1+\Delta t\lambda)$。对任意正步长，精确求解后的扰动都不会在质量范数下放大。持续供热时平均温度仍可上升。实际计算还受时间截断误差、浮点精度和迭代收敛限制。

## 线性求解和微弱热源

[接口](../include/heat2d/implicit.hpp)由 `advance_implicit` 提供。[PCG](../src/implicit.cpp)在同一次调用内复用 CSR 和工作向量，每步以上一层温度为初值，用 Jacobi 对角预条件 $z_i=r_i/A_{ii}$。递推残差到达阈值或用尽迭代次数时，重新计算

$$
\eta=\frac{\lVert b-Ax\rVert_2}{\lVert b\rVert_2}.
$$

若递推残差低估误差且还有预算，就从重算残差重启。右端项精确为零时取唯一零解。非零量下溢到零、非法物性和异常曲率均报错。成功后才写回两层缓冲。零步调用只对当前层施加定温约束，某一步求解失败则两层保留在上一次成功提交的状态。

**为什么初值已经过容差线还要校正？** [微弱加热回归](../tests/implicit_tests.cpp)用 3×3 等距节点，间距、初温、热容、导热系数和步长均为 1，四边绝热，均匀源项 $Q=2^{-42}$。每步真实温升低于默认相对容差，但双精度可以表示。若零次迭代就接受非零残差，下一步遇到的仍是完全相同的问题。

| 版本 | 16 步总迭代次数 | 九节点终温 | 最大绝对误差 |
|---|---:|---:|---:|
| `d1a6793` 初值仅需通过相对容差 | 0 | 1 | 3.638×10⁻¹² |
| `3e0020c` 初始残差非零时至少校正一次 | 16 | 1.000000000003638 | 0 |

该修正避免上述停滞。若升温本身小于浮点数可分辨的间隔，仍需重新选择变量尺度或积分步长。一次校正也不能替代独立的能量检查。

## 独立验收与适用范围

1. **矩阵和手算。** `implicit_fields` 检查 CSR 列号、行和、非对角成对相等，以及 3×3 全定温边界的单个自由节点。中心初温 1、边界 0、$Q=2$、步长 2，手算新中心温度 $(1+2\times2)/(1+4\times2)=5/9$。另测绝热常温、均匀升温、失败回滚和下溢拒绝。
2. **独立直接解。** [Python 对照](../tests/implicit_reference.py)把每个面作为双节点热导块加入稠密矩阵，保留定温节点并替换为单位行，用带部分选主元的高斯消去法求解。5×4 非均匀节点上覆盖 $3^4=81$ 种边界组合，每种比较一个小步及三个大步的各步结果，再加一次零右端，每种方法共 325 次。以下为初版 Jacobi 结果，三种方法的对照见[验证记录](../evidence/accuracy/validation.log)。最大温差 $1.53\times10^{-11}$，独立重建的最大相对残差 $7.51\times10^{-13}$。另检查 CSV 的 7+10 步续算和 17 步连续推进逐字节一致、迭代超限无结果输出、过大的显式步长被拒绝。
3. **隔离时间误差。** [时间实验](../scripts/implicit_study.py)固定单位正方形每轴 $n=32$ 个区间、零定温边界，取初温 $\sin(\pi x)\sin(\pi y)$，$k=C=1$，$Q=0$。五点离散模态的衰减率是 $\lambda_h=8n^2\sin^2(\pi/(2n))$。终止时刻 $t=1/16$，以 $e^{-\lambda_h t}$ 为参照测量时间误差，另以 $(1+\lambda_h\Delta t)^{-m}$ 检查 $m$ 步离散解。[七档步长](../evidence/implicit/convergence.csv)的离散模态最大误差为 $3.66\times10^{-14}$，最后两组时间收敛阶为 0.9951、0.9975。
4. **非均匀网格的热量收支。** [独立核算](../tests/material_balance.cpp)按坐标重算控制体和材料热阻。用新时间层的面热流，计入定温控制体的热源和恒温器反力。L 形材料分区上跑绝热、绝热加热、NRRN、DRNR、DNDR 五组，每组 200 步，步长为对应显式上限的 8 倍。使用 $10^{-15}$ 线性容差，[节点、材料区、全域单步残差](../evidence/implicit/balance.csv)最大值分别为 $8.96\times10^{-15}$、$2.03\times10^{-14}$、$2.55\times10^{-14}$，均小于 $10^{-12}$。累计残差峰值 $3.76\times10^{-13}$，验收线为 $10^{-11}$。同时检查两区界面热流相消及逐步与批量推进的两个缓冲区逐值相同。

### 收支对线性容差的敏感性

固定 DNDR，即左侧与下侧定温 30、右侧外法向梯度 −1、上侧对流系数 25、环境温度 5。对照[校正前](../evidence/implicit/sensitivity_before.csv)和[校正后](../evidence/implicit/sensitivity.csv)的累计热量误差峰值。这里的“零次”指直接接受初值的时间步。

| 相对容差 | 零次步数，前 → 后 | 总迭代次数，前 → 后 | 累计热量误差峰值，前 → 后 | 修正后是否通过严格收支 |
|---|---:|---:|---:|---|
| 10⁻¹² | 109 → 0 | 958 → 1,067 | 3.44×10⁻⁹ → 1.65×10⁻¹⁰ | 否 |
| 5×10⁻¹⁵ | 90 → 0 | 1,310 → 1,400 | 1.20×10⁻¹¹ → 5.51×10⁻¹³ | 是 |
| 10⁻¹⁵ | 85 → 0 | 1,432 → 1,517 | 2.80×10⁻¹² → 2.07×10⁻¹³ | 是 |

默认容差下，基线从第 92 步起连续接受旧温度。该步累计误差约为 $6.72\times10^{-11}$，后续温度不再改变，未抵消的净输入功率仍在累计。修正后误差约降为原来的 1/21。**默认参数仍未达到这组严格的绝对热量阈值。** 需要该精度时，对本算例使用收紧的容差并单独复核能量。其他网格和量纲需另做敏感性试验，过严容差有可能低于浮点精度可达范围。

### 同一终止时刻的材料场对照

[双层解析解与二维制造解](material.md)都推进到 $t=1/64$。下表为[全场最大绝对温度误差](../evidence/implicit/comparison.csv)。显式取不超过其上限 80% 的等步长，隐式使用默认线性容差。

| 算例和网格区间数 | 显式 | 隐式 1 步 | 隐式 4 步 | 隐式 16 步 | 隐式与显式同样步数 |
|---|---:|---:|---:|---:|---:|
| 双层 27×6 | 0.013775（126 步） | 0.044465 | 0.018277 | 0.013067 | 0.013362 |
| 连续变物性 16×16 | 0.003137（156 步） | 0.002593 | 0.002974 | 0.003091 | 0.003129 |

双层算例中隐式 16 步需要 464 次 PCG 迭代。只凭步数无法判断哪条路径更快。二维制造解的时间项为线性函数，时间差分对精确节点值给出精确导数，空间误差及其随时间的传播仍会影响终值。表中总误差随步数变化的方向不能用来估算时间阶。

## 复算数据与回归

> `git archive d1a6793` 的旧策略对照需要原开发历史。当前快照可直接回放存档，详见[复现范围](evidence.md#snapshot-scope)。

接续前面的构建。所有对照结果写入构建目录，避免覆盖存档。

```bash
out="$b/check"
mkdir -p "$out"
python3 -B tests/implicit_reference.py "$exe"
python3 -B scripts/implicit_study.py --exe "$exe" --out "$out"
"$b/material_balance" implicit > "$out/balance.csv"
"$b/material_balance" sensitivity > "$out/sensitivity.csv"
"$b/material_balance" | cmp - evidence/material/balance.csv
~/.venvs/science/bin/python -B scripts/implicit_plot.py "$out"
for file in balance.csv sensitivity.csv convergence.csv comparison.csv verification.png
do
  cmp "$out/$file" "evidence/implicit/$file"
done
```

在包含两个提交的本地仓库中可单独复算旧策略。`sensitivity` 输出各档是否达到严格预算，只有最严一档必须通过。`material_balance implicit` 要求五组全部通过。

```bash
base=$(mktemp -d "$b/baseline.XXXXXX")
git archive d1a6793 | tar -x -C "$base"
cmake -S "$base" -B "$base/rel" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$base/rel" --target material_balance -j 4
"$base/rel/material_balance" sensitivity | cmp - evidence/implicit/sensitivity_before.csv
```

同一工具链可逐字节比对。跨工具链优先看数值阈值，图像字节还受字体和 Matplotlib 版本影响。完整测试见[验证记录](../evidence/implicit/validation.log)。启用 OpenMP 和 MPI 的构建会回归已有并行模块，隐式求解仍在单进程单线程上运行。

源码对照选用 PETSc v3.22.4 的 [CG 迭代](https://github.com/petsc/petsc/blob/v3.22.4/src/ksp/ksp/impls/cg/cg.c#L305-L318)和[最终残差重算](https://github.com/petsc/petsc/blob/v3.22.4/src/ksp/ksp/interface/itfunc.c#L746-L765)。本轮只核读上游源码，未复制、链接或运行 PETSc。
