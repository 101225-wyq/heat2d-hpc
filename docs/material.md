# 空间变物性、多材料界面与体积热源

**H103～H104 · 2026-12-28 · `299fbe8`**　串行入口 `heat2d_material` 接受每个节点独立的导热系数、体积热容、体积热源和初温。双层平板与二维变系数算例的最大误差收敛阶分别为 1.992 和 1.999。两侧导热系数相差 1,000 倍时，双层稳态热流的最坏相对误差为 $8.17\times10^{-13}$。

![两层导热率、温度剖面与网格收敛](../evidence/material/verification.png)

适用于单位厚度的矩形域、按轴非均匀的节点网格、随空间变化的静态标量物性和恒定体积源。两种材料理想接触，界面落在相邻节点的中点。同一份 CSV 可以改用[后向 Euler 隐式推进](implicit.md)。显式推进已接入[OpenMP 和 MPI](material-parallel.md)，可复核界面与进程切口重合、错开和垂直相交时的热量收支。温度相关物性、非零接触热阻与不在相邻节点中点的界面尚未覆盖。这里使用独立的合成算例。

## 运行与续算

在仓库根目录用 C++17、CMake 3.22+、Ninja 和 Python 3.9+ 复现。CLI 和 C++ 测试本身不依赖 Python。CMake 检测到 Python 后会在显式材料模块增加收敛与输入验证两项测试。

```bash
set -euo pipefail
b=build-material
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j 6
ctest --test-dir "$b" -R '^material_' --no-tests=error --output-on-failure
exe="$b/heat2d_material"
bc=(D:100 D:20 N:0 N:0)
"$exe" limit examples/two_layer.csv "${bc[@]}"
"$exe" solve examples/two_layer.csv 100 0.002 "${bc[@]}" > "$b/step100.csv"
"$exe" solve "$b/step100.csv" 100 0.002 "${bc[@]}" > "$b/step200.csv"
"$exe" solve examples/two_layer.csv 200 0.002 "${bc[@]}" > "$b/direct.csv"
cmp "$b/step200.csv" "$b/direct.csv"
```

[最小样例](../examples/two_layer.csv)含 6×3 个节点。左侧 $k=1,C=4,Q=32$，右侧 $k=4,C=1,Q=8$。将四条边按左、右、下、上的顺序传入。本机算出的上限约为 0.00376923。100 步后，底边从左到右的温度约为 100、62.6284、36.7894、27.1151、23.5096、20。

| CSV 列 | 要求 |
|---|---|
| `i,j` | 从零开始，先沿 x 连续递增，再转下一行，底行 `j=0`。每行节点数相同，至少 3×3 |
| `x,y` | 单位 m，轴坐标严格递增。同一列的 x 和同一行的 y 必须相同 |
| `k` | 导热系数，W/(m·K)，有限正数 |
| `capacity` | 体积热容 $C=\rho c_p$，J/(m³·K)，有限正数 |
| `source` | 恒定体积热源 $Q$，W/m³，正值加热、负值吸热 |
| `u` | 当前温度，所有温度与环境温度使用相同基准 |

[读写代码](../src/material_cli.cpp)要求表头恰为 `i,j,x,y,k,capacity,source,u`，每行八个无引号的数字。输出沿用输入格式，保留双精度往返所需有效位。续算时显式给出边界、后续步数和步长，输出文件须另取路径。CSV 只存当前层，不保存累计时间、固定边界配置或上一层。

## 守恒离散与稳定性

求解方程

$$
C(\boldsymbol{x})\frac{\partial T}{\partial t}
=\nabla\cdot(k(\boldsymbol{x})\nabla T)+Q(\boldsymbol{x}).
$$

[物性表](../include/heat2d/material.hpp)和温度场采用相同的行优先编号，包含边界节点。每个控制体 $P$ 的体积为 $V_P=w_xw_y$，靠壁时只取相邻间距的一半。共享面面积为 $A_f$，相邻节点距离为 $d$。两个半间距的热阻串联给出

$$
G_{PN}=\frac{A_f}{d/(2k_P)+d/(2k_N)}
       =\frac{A_f}{d}\frac{2 k_P k_N}{k_P+k_N}.
$$

[系数组装](../src/material.cpp)用 $2k_{\min}/(1+k_{\min}/k_{\max})$ 计算调和均值，避免直接相乘溢出。两侧对同一面使用相同导热热导。由于两侧的 $C_PV_P$ 可以不同，等量热量流入和流出时两侧温度变化幅度可以不同。若实际界面偏离中点，需要分别给定两侧长度和热阻。

令外法向温度梯度为 $g$，Robin 对流换热系数为 $h$，则自由节点采用显式 Euler 更新

$$
C_PV_P\frac{T_P^{n+1}-T_P^n}{\Delta t}=
\sum_N G_{PN}(T_N^n-T_P^n)+Q_PV_P+
\sum_{f\in N_b} k_P g_f A_f+
\sum_{f\in R_b} h_f A_f(T_{\infty,f}-T_P^n).
$$

角点的两个自然边界分别计入，体积源只计一次。Dirichlet 节点在零步和每次推进时保持指定温度，两个相邻定温边必须相容。固定温度所需的维持功率在热量核算中单独计入，包含固定控制体内的发热。

更新式要求旧层中心温度的权重非负。对全部自由节点取最小值得到充分的单调性条件

$$
0<\Delta t\le
\min_{P\ \mathrm{free}}
\frac{C_PV_P}{\sum_N G_{PN}+\sum_{f\in R_b}h_f A_f}.
$$

$Q$ 和 $g$ 在本模块中不依赖温度，故不改变这个系数上限。有热源时温度仍可超过初始最大值。实际代码逐点核算两方向的总损失率，向下修正舍入后可能使总权重超过 1 的步长。无效形状、物性、边界、时间步和不可表示的系数在投影前拒绝。若推进中温度溢出，`current()` 保留最后成功的状态，备用层可能只写入了一部分。

[常物性模块](../src/nonuniform.cpp)和新入口共用权重检查、时间步缩放、温度更新与宽精度回退。空间变系数使权重依赖两个坐标，当前串行基准为每个节点保存两组方向权重，在一次推进中复用。`limit` 查询无需分配全场权重。此设计会比常物性沿轴存储占用更多内存。

## 数值验证

[验证脚本](../scripts/material_study.py)通过 CLI 从 CSV 运行，在 $t=1/64$ 观察误差。每档取 $m=\lceil t/(0.8\Delta t_{\max})\rceil$，令 $\Delta t=t/m$。最大误差覆盖全域，$L_2$ 用控制体体积加权。两档区间数分别为 $N_1,N_2$ 时，观测阶为 $\log(E_1/E_2)/\log(N_2/N_1)$。这里同时加密空间和时间，显式 Euler 的时间精度仍为一阶。

### 1. 双层平板的稳态通量

在非均匀网格上让 $x=0.36$ 的界面位于 $0.29$ 与 $0.43$ 的正中。左右壁温度为 100 和 20，上下绝热，无热源。从解析稳态开始推进 8 步，检查解是否保持，同时按每段真实热阻独立重建所有横向热流。

$$
q_x=\frac{80}{0.36/k_L+0.64/k_R}.
$$

| $k_L$ | $k_R$ | 解析热流密度 | 最大相对误差 |
|---:|---:|---:|---:|
| 1 | 4 | 153.8462 | 1.11×10⁻¹⁵ |
| 4 | 1 | 109.5890 | 2.46×10⁻¹⁵ |
| 1 | 1000 | 221.8279 | 4.42×10⁻¹⁴ |
| 1000 | 1 | 124.9297 | 8.17×10⁻¹³ |

四组的温度变化均为 0。此项检验稳态保持性，瞬态精度另由下述两个算例验证。[逐组热流记录](../evidence/material/contact.csv)

### 2. 双层平板的瞬态解

单位正方形在 $x=0.5$ 处分层，两侧 $k=1,4$，各自取 $C=4/k,\ Q=32/k$。令热阻坐标 $r(x)=\int_0^x 1/k(s)\,ds$，总热阻 $R=r(1)=5/8$。由于 $kT_x=T_r$，两层均满足 $4T_t=T_{rr}+32$，精确解为

$$
T=100-80r/R+16r(R-r)+10\sin(\pi r/R)e^{-\pi^2t/(4R^2)}.
$$

温度和法向热流在交界处连续。沿 x 使用 9、27、81、243 个区间，始终将界面置于两节点正中。y 方向为 6 个不等距区间，上下绝热。初温由 $t=0$ 的精确解给定，与最小 CSV 示例的均匀初温不同。

### 3. 二维连续变物性制造解

取 $k=1+x+2y,\ C=1+xy$，目标温度 $T=20+3t+\cos(\pi x)\cos(\pi y)$，四边绝热。将解析导数代入 $Q=3C-k\nabla^2T-T_x-2T_y$，得到随位置变化、有正有负的体积源。在两轴偏置分别为 0.45 和 −0.35 的网格上从 8×8 区间加密到 64×64。

| 测试 | 最细网格最大误差 | 最大误差阶 | 加权 $L_2$ 误差 | $L_2$ 阶 |
|---|---:|---:|---:|---:|
| 双层平板 | 1.7603×10⁻⁴ | 1.9921 | 7.9896×10⁻⁵ | 1.9999 |
| 二维连续变物性 | 1.9679×10⁻⁴ | 1.9991 | 6.8754×10⁻⁵ | 2.0032 |

末两次加密的两种阶数均需介于 1.85 和 2.15 之间。[逐档误差](../evidence/material/convergence.csv) · [剖面明细](../evidence/material/profiles.csv)

### 4. 材料分区与全域收支

[热量核算](../tests/material_balance.cpp)在 7×5 个非等距节点上安排 L 形材料界面，独立从坐标重建体积和半间距热阻。对区域 $S$ 每步计算

$$
\mathcal R_S=\sum_{P\in S} C_P V_P(T_P^{n+1}-T_P^n)
+\Delta t\left(\Phi_{\mathrm{wall},S}+\Phi_{\mathrm{cut},S}-\sum_{P\in S} Q_P V_P\right).
$$

所有流出功率取正，跨区通量在两侧分别算一次并检查异号抵消。定温节点 $P$ 的维持功率取 $Q_PV_P$ 减去内部连边流出功率和已知的自然边界流出功率。全域累计检查直接比较初始储热、最终储热和累计源项与外流量。

绝热无源、绝热有源、NRRN、DRNR、DNDR 各推进 200 步。节点、分区、全域单步残差峰值分别为 $3.45\times10^{-16}$、$1.54\times10^{-15}$、$1.47\times10^{-15}$，均低于 $10^{-12}$。全域累计残差峰值为 $1.0011\times10^{-14}$，限值为 $10^{-11}$。每个算例连续推进 200 步与逐步调用的两个温度层完全相同。[逐算例收支](../evidence/material/balance.csv)

[单元测试](../tests/material_tests.cpp)对 81 种边界排列执行 0、1、2、17 步连续调用。常物性、无源退化时共 324 次双层对照，与已有非均匀串行结果的最大绝对差为 0。另检查手算系数、稳定极限、上限的下一个浮点数、异常回滚和大温差。[CLI 测试](../tests/material_cli.py)覆盖 17+23 步续算及 18 个非法输入。

在构建目录的临时副本分别把调和均值改成算术均值、把体热源计入两次。三类验证均拒绝两个错误版本。双层算例加密到 81 个区间时，最大误差阶分别降至 0.985 和 0.048。正式求解器保留原实现。

## 重建数据和图片

```bash
"$b/material_balance" > "$b/balance.csv"
python3 -B scripts/material_study.py --exe "$exe" --out "$b/study"
cmp "$b/balance.csv" evidence/material/balance.csv
for name in contact convergence profiles; do
  cmp "$b/study/$name.csv" "evidence/material/$name.csv"
done
~/.venvs/science/bin/python -B scripts/material_plot.py "$b/study"
```

绘图用 Matplotlib 和中文字体，可替换为安装依赖的解释器。逐字节比较仅适用于相同环境。其他环境以误差、收支与收敛阶验收。[工程验证日志](../evidence/material/validation.log)

源码对照可看 FiPy 4.0.3 的[面调和插值](https://github.com/usnistgov/fipy/blob/64635bf8ed6bc51431edb7d6cf1495ff68ac18a7/fipy/variables/harmonicCellToFaceVariable.py#L35-L46)及[源项体积权重](https://github.com/usnistgov/fipy/blob/64635bf8ed6bc51431edb7d6cf1495ff68ac18a7/fipy/terms/sourceTerm.py#L28-L34)。FiPy 从单元中心插值到网格面。本例用节点中点定义控制体面，两段距离恰好相等。仅作源码对照，未复制或运行上游。
