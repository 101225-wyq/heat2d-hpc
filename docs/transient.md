# 固定强链后，时间步和初温如何影响 PCG 首扫方向

**H125～H126 · 2026-12-29 · `2030ead`**　串行 Backward Euler 新增可选 `sweep-transient`，和[上一版](geometry.md) `sweep-geometry` 共用双向对称扫线。20 组计时中，选中较快固定方向的次数从 6 次增至 15 次。各组整次中位耗时合计降低 3.08%，总迭代数却增加 2.15%。固定 YXY 的合计时间还低 24.71 ms。保留默认 Jacobi，暂不把这个局部模型推广到其它网格或硬件。

| 比较集 | 总迭代旧 → 新 | 选择中位 µs | 整次中位数合计 ms | 节时 | 较快固定方向命中 |
|---|---:|---:|---:|---:|---:|
| 正序 20 组，各 8 轮 | 10,955 → 11,190 | 23.84 → 34.47 | 3,552.04 → 3,481.52 | 1.99% | 4 → 19 |
| 反序 20 组，各 8 轮 | 10,955 → 11,190 | 23.51 → 34.36 | 3,560.44 → 3,422.51 | 3.87% | 3 → 16 |
| 合并 20 组，各 16 轮 | 10,955 → 11,190 | 23.79 → 34.52 | 3,542.45 → 3,433.45 | 3.08% | 6 → 15 |
| 其中去掉两个历史案例的 18 组 | 10,089 → 10,262 | 23.79 → 34.52 | 3,264.65 → 3,142.27 | 3.75% | 4 → 15 |
| 其中未标定时间步的 8 组 | 4,334 → 4,453 | 24.33 → 35.16 | 1,420.58 → 1,384.32 | 2.55% | 2 → 6 |

迭代数按每种输入只计一次。选择列取各组中位数的中位数。合并时把同组的两批原始时间放在一起排序，底部两个子集有重合。各组命中按同一批次固定 XYX、YXY 的整次中位耗时判定。两批各自的结果与合并排序可能不同。

![固定网格上的方向选择、迭代次数、选择成本和求解总耗时](../evidence/transient/comparison.png)

## 两个历史案例是否解决

对偏心三连和四连的 `mix` 初温、32 步组合各追加 24 轮。下表合并主试验 16 轮和专项 24 轮。两例都从 X 首扫改成 Y 首扫。

| 布局 | 迭代数 | 选择 µs | 整次中位 ms | P90 ms | 同轮新版更快 | 同轮差中位 ms |
|---|---:|---:|---:|---:|---:|---:|
| 偏心三连 17/9 | 416 → 448 | 22.81 → 33.40 | 127.98 → 124.90 | 142.15 → 138.53 | 23/40 | −1.06 |
| 四连 26/16 | 450 → 480 | 25.37 → 36.98 | 152.37 → 153.85 | 178.99 → 179.74 | 26/40 | −1.61 |

- 偏心三连合并节时 2.41%。固定 XYX/YXY 为 126.69/125.64 ms。主试验前 16 轮两种固定法只差 0.09 ms，合并后较快方向反转。
- 四连合并中位耗时增加 0.97%。固定 XYX/YXY 为 151.54/153.48 ms。正序、反序、专项三批的新版相对节时率分别为 −4.45%、−5.25%、+1.28%。同轮差先相减再取中位，两列中位数之差先排序再相减，结果可以异号。
- [整块配对重采样](../scripts/transient_sensitivity.py)固定每个案例和批次，按 4 轮完整轮换块有放回抽取，保留同轮所有方法。随机种子 126，5,000 次。20 组相对旧版节时率的 2.5%～97.5% 分位区间为 [2.25%, 4.65%]。相对固定 YXY 为 [−1.48%, 0.55%]。40 轮三连和四连相对旧版分别为 [−2.97%, 3.97%]、[−6.51%, 3.23%]。单例方向优势都不稳定。每批只有 2 或 6 个完整块，区间只描述本次样本的重采样波动，无法代表跨日和跨机器表现。

[逐轮耗时](../evidence/transient/samples.csv) · [两批合并](../evidence/transient/summary.csv) · [批次明细](../evidence/transient/batches.csv) · [40 轮专项合并](../evidence/transient/prior.csv)

## 时间步和初温的影响

[控制矩阵](../scripts/transient_run.py)固定单位正方形、绝热边界、导热系数和体积热容量均为 1、体热源 0.25，终止时刻 $1/64$。两张网格的布局各自固定。第一张每轴 30 个区间，X/Y 起点为 8/19，连续三段，压缩倍率 17/9。另一张每轴 32 个区间，起点 8/8，连续四段，倍率 26/16。起点是从零计的短间距下标，见[网格构造](../tools/pair_layout.hpp)。比较的是同一网格同一物理输入的求解方法。改变时间步会改变离散误差，跨步数只要求满足同一误差上限。

用 $C_{ij}=\cos(i\pi x)\cos(j\pi y)$ 定义[六种初温](../tools/accuracy_case.hpp)，共同常数项为 1。每一项在解析解中乘以 $\exp[-(i^2+j^2)\pi^2 t]$，另加 $0.25t$。

| 初温模式 | 常数项以外的初值 |
|---|---|
| `smooth` | $C_{11}$ |
| `x`、`y` | $0.25C_{20}$、$0.25C_{02}$ |
| `mix` | $C_{11}+0.10 C_{32}+0.05C_{20}$ |
| `tilt-x`、`tilt-y` | $C_{11}+0.05C_{20}$、$C_{11}+0.05C_{02}$ |

令步数为 $N$，$\Delta t=1/(64N)$。24 步的 `mix` 预试终温最大误差为 0.003309 和 0.003269，均超过 0.003，四连的超差场景纳入拒绝测试。正式控制矩阵用 2 张网格 × 14 种步数 × 6 种初温，共 168 组。

![每步平均迭代与迭代降幅，蓝色行列交点为标定组](../evidence/transient/controls.png)

**固定初温改变步长**　每步系统为 $(M+\Delta t K)u_{j+1}=M u_j+\Delta t f$，以前一步温度作初猜，初始残差在精确算术下是 $\Delta t(f-Ku_j)$。缩短步长既减弱扩散耦合相对于质量项的强度，也缩小同一温度下的初始残差。三连 `mix` 从 28 步到 64 步，XYX 每步平均从 14 降到 10，YXY 从 14 降到 11，整个时段的迭代却从 392/392 增到 640/704。32、40、48 步时 X 的迭代节省比例分别为 7.14%、0、8.33%。两种方向越过收敛阈值的时点不同，二者相对优势不随时间步单调变化。

**固定步长改变初温**　矩阵与扫线因子不变，初始残差的大小和空间分量改变。四连 48 步，`smooth` 两方向都是 624 次，`x` 都是 576 次，`y` 为 576/623。只把单向模态由 X 转到 Y，YXY 就多 47 次迭代。另一个反例是四连 40 步，`smooth` 与 `mix` 的 X 向梯度能量占比仅从 0.500 变到 0.516，XYX 却从 558 降至 532 次。单个能量比不能恢复完整频谱，初温幅值和频率的影响也没有完全分离。

**是否受停止规则影响**　[PCG 迭代](../src/implicit.cpp)仅在递推残差过线或达到迭代上限时重算 $b-Ax$，确认相对残差达标再接受。诊断时额外独立重算每次迭代的真实残差，复用已用完的 `ap`，不改递推向量。两固定法合计 15,456 个时间步中，仅两步的真实残差比接受时刻提前一次过线。四连 `tilt-x` 的 36 步算例第 20 步，YXY 第 14 次为 9.9871×10⁻¹⁴，第 15 次接受。四连 `y` 的 44 步算例第 21 步，XYX 第 12 次为 9.9954×10⁻¹⁴，第 13 次接受。这种差异不足以解释几十次的差距。保存了[各组迭代分布](../evidence/transient/audit.csv)和[20 个实测组合及两个临界事件的逐步记录](../evidence/transient/history.csv)。

## 临界区模型与误选

[选择入口](../src/implicit.cpp)每次推进只执行一次。新策略沿用旧版选出的分块或扫线。只有同时满足以下条件，才调用[局部修正](../src/transient_selection.hpp)。

1. 上一版 `geometry_used` 为真，且预测推进成本比距 1 不超过 0.015。三连每轴为 30 个区间，四连为 32 个区间。仍受[原网格位置、热导分布和倍率范围](geometry.md#如何选择方向)约束。
2. 单位正方形，四边零法向梯度，材料及恒定源项与本页一致，28 至 64 步，终点为 $1/64$，相对容差 $10^{-13}$，初温具有非零差分能量。其它条件回到 `sweep-geometry`。同类网格的其它位置和倍率、不同频率及幅值仍须独立验证。模型不读取布局名或初温标签。

每条自由节点间的边只算一次，以装配后矩阵的非对角权重计算 $E_x=\sum_{(i,j)\parallel x}(-A_{ij})(u_i^0-u_j^0)^2$，Y 向类似，令 $p=E_x/(E_x+E_y)$。时间步的公共因子在比值中消去。用[固定扫线数据](../evidence/transient/controls.csv)在每张网格对 `smooth`、`x`、`y` 和 $N=28,32,\ldots,64$ 的交叉组合标定，共 60 个点。记 $g=\log(I_Y/I_X)$，先沿 $1/(64\Delta t)$ 线性插值，再将双向基模估计与占优轴单向模态估计按 $w=|2p-1|$ 混合。

$$
\hat g=(1-w)g_{11}+w g_{\rm axis},\qquad
\widehat{I_X/I_Y}=e^{-\hat g},\qquad
\widehat{T_X/T_Y}=1.07306\,e^{-\hat g}.
$$

单位成本比 1.07306 取自[上一轮 16 组](../evidence/geometry/summary.csv)固定法每次迭代推进成本比的上四分位数。此处只在预期迭代降幅超过 6.81% 时选 X，其余选 Y。旧版门槛是 5.54%。这是一种偏向单次成本较低方向的经验规则。求解期间不动态换向。用[独立脚本](../scripts/transient_fit.py)按间距与初温公式重建梯度能量，复算两种策略的成本比和方向，全部吻合。

| 迭代比预测 | 组数 | 旧版平均绝对误差 | 新版平均绝对误差 |
|---|---:|---:|---:|
| 同一批标定步数，保留 `mix` 和两个倾斜模态验证 | 60 | 0.02959 | 0.00466 |
| 未标定的 34、42、50、58 步，全部初温 | 48 | 0.03047 | 0.02252 |

**门槛单独有多少用**　把每种选择映射到主试验中对应固定法的中位耗时，得到下表。此处没有加入自动选择开销，仅作离线分解，不能代替实测整次耗时。

| 迭代预测 | 单次成本比 | 选 X | 命中 | 固定耗时合计 ms |
|---|---:|---:|---:|---:|
| 网格 | 289/273 | 20 | 6 | 3,542.55 |
| 网格 | 1.07306 | 0 | 14 | 3,408.74 |
| 时间步和初温 | 289/273 | 7 | 17 | 3,399.01 |
| 时间步和初温 | 1.07306 | 5 | 15 | 3,402.18 |

新迭代预测下两种价格只在两个历史案例上分歧。保守门槛在主试验少命中 2 组，追加复测后其中一组最快方向发生变化。仍有三连 34 步 `mix` 的插值误判，预测 X，固定 X/Y 实测 128.98/122.47 ms。更新门槛前应先用其它批次验证。

## 实测方法与验收

- 环境为 Ubuntu 24.04 WSL2、Ryzen 9 8945HX、G++ 13.3、Release `-O3 -DNDEBUG -ffp-contract=off`，未锁频。串行单线程，`taskset` 绑定逻辑 CPU 8。计时与编译、全量回归分开。模型只针对串行隐式路径，OpenMP 和 MPI 测试覆盖原有并行功能。
- [20 个计时组合](../scripts/transient_run.py)均不在 60 个标定点中，含 2 个已知问题、10 个其它初温组合和 8 个新步数组合。两批启动顺序相反，另加两组专项。每个组合单独进程，原向与转置先审计，各方法预热一次，再按[四法 Williams 顺序](../tools/accuracy_measure.hpp)平衡位置与前序，正式计时共 1,472 次。`steady_clock` 包住整个 `advance_implicit`，含装配、选择、分解及时间推进，初温复制、逐次追踪、热量审计与写盘在计时外。P90 取从小到大第 $\lceil0.9n\rceil$ 个值。
- 实测 20 组固定法每组的 X/Y 单次推进成本比中位数为 1.081。新版改变 15 组方向，涉及组整次中位耗时合计下降 3.97%。全部 320 对中赢 221 对。固定 YXY 合计为 3,408.74 ms，比新模型低约 0.72%。未换向组也出现毫秒级差别，选择时间增加约 11 µs 只能解释很小一部分。
- 所有计时调用的选择、迭代、最大真实残差及末两层场均与本次审计一致。原向自动法与对应固定法两层场、逐步收敛信息一致。复测和初始审计的原向温度、历史文件逐字节相同。
- [独立谱解](../scripts/transient_reference.py)从间距重建两个方向的质量与刚度，分别对 $M^{-1/2} K M^{-1/2}$ 求特征对，用 $[1+\Delta t(\lambda_x+\lambda_y)]^{-j}$ 复算最后两层。[另行测试](../tests/transient_reference.py)检查广义特征对、质量正交性、六种初温的 1 步与 7 步二维稠密解，以及坏记录拒绝。可对照 [NumPy 的特征对测试](https://github.com/numpy/numpy/blob/afcbc6d21a88a7b59c5bfe115198e24ed51b3dae/numpy/linalg/tests/test_linalg.py#L1280-L1300)。

以下为 168 组 × 4 法的原向最大值，审计 30,912 个时间步，另有等量转置核验。单步收支按控制体重算储热增量加净流出减体热源，累计量由当前总储热相对初温及累计输入独立计算。

| 指标 | 最大值 | 门槛 |
|---|---:|---:|
| 终温对连续解析解的绝对误差 | 0.00291744 | ≤0.003 |
| 末两层与固定 XYX、转置还原、离散谱解的最大绝对差 | 7.520×10⁻¹²、6.525×10⁻¹²、7.673×10⁻¹² | 各 <10⁻⁹ |
| 接受步的真实相对残差 | 9.99769×10⁻¹⁴ | ≤10⁻¹³ |
| 节点、分区、全域单步热量差绝对值 | 1.845×10⁻¹⁵、1.318×10⁻¹⁴、1.689×10⁻¹⁴ | 各 <10⁻¹² |
| 累计热量差绝对值 | 6.137×10⁻¹³ | <10⁻¹¹ |

[选向测试](../tests/selector_tests.cpp)覆盖 74 组固定法等价对照和 6 组超限保护。[独立稠密解](../tests/implicit_reference.py)共 4,979 次，含 15×325 个标准结果、44 个转置相关结果和 60 个强链结果。标准最大温差 2.91×10⁻¹¹，强链最大温差 1.453×10⁻¹¹。小系统走旧版回退路径，另用 30 区间、40 步 `smooth` 验证 CLI 确实换向，超限时无部分输出。[多材料与混合边界](../evidence/transient/balance.csv)另测 15 法 × 5 组 × 200 步，容差 10⁻¹⁵，最大单步和累计全域热量差为 3.652×10⁻¹⁴ 和 9.163×10⁻¹³。

[完整记录与校验值](../evidence/transient/validation.log)含四种配置。Release 串行 85/85、无 Python 70/70、ASan + UBSan 85/85、OpenMP + MPI 293/293。代码提交干净构建的基准二进制与实测一致。使用存档原始测量重算 8 份 CSV 和两张图，逐字节相同。

## 复现

在 Heat2D 根目录运行 Bash。核心构建使用 CMake、Ninja、C++17。归档回放仅需 Python 3.9+ 标准库。0 轮执行审计和一次预热，正式轮数应为 4 的倍数。最后的输出目录参数可选，提供时需已存在。真实残差追踪文件只在此时生成。

```bash
b=build-transient
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j8
ctest --test-dir "$b" --no-tests=error --output-on-failure -j5
demo=$(mktemp -d "$b/example.XXXXXX")
"$b/heat2d_direction" transient mix four-chain 32 32 26 16 32 .003 1e-13 0 "$demo" > "$demo/results.csv"
"$b/heat2d_material" implicit examples/two_layer.csv 10 .04 D:100 D:20 N:0 N:0 \
  1e-13 2000 sweep-transient > "$demo/layers.csv"
python3 -B scripts/transient_fit.py
python3 -B scripts/transient_report.py
python3 -B scripts/transient_sensitivity.py
```

完整重新测量需 NumPy，绘图另需 Matplotlib 和中文字体。本机 Python 3.12.3、NumPy 2.5.5、Matplotlib 3.11.2。确认 `taskset -pc $$` 允许使用 CPU 8。先并发运行不计时的控制组，验证后再逐个串行计时。预留独立的新目录，保留每个输入的两层温度和逐步历史。重测的墙钟时间会变化。若编译器或浮点设置改变固定法的停止点，应先复核标定表再分析新计时。

```bash
set -e
b=build-transient
h=$(mktemp -d "$b/study.XXXXXX")
py="$HOME/.venvs/science/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cpu=8
d="$h/report"
"$py" -B tests/transient_reference.py
python3 -B scripts/transient_run.py --exe "$b/heat2d_direction" --out "$h/raw" --batch controls --jobs 8
"$py" -B scripts/transient_verify.py --raw "$h/raw" --out "$d" --controls-only
for k in forward reverse prior
do
  python3 -B scripts/transient_run.py --exe "$b/heat2d_direction" --out "$h/raw" --batch "$k" --cpu "$cpu"
done
"$py" -B scripts/transient_verify.py --raw "$h/raw" --out "$d"
python3 -B scripts/transient_fit.py --data "$d"
python3 -B scripts/transient_sensitivity.py --data "$d"
"$py" -B scripts/transient_plot.py --data "$d" --out "$d"
for m in none jacobi line-x line-y line-add line-xyx line-yxy block-xy block-auto block-var adaptive-v1 adaptive sweep-cost sweep-geometry sweep-transient;do
  "$b/material_balance" implicit "$m" > "$h/$m.csv"
done
PYTHONPATH=scripts python3 -B - "$h" "$d" <<'PY'
from pair_report import VAR_METHODS,read,table
import sys
from pathlib import Path
w,d=map(Path,sys.argv[1:])
rows=[dict(method=m,**r) for m in (*VAR_METHODS,"adaptive-v1","adaptive","sweep-cost","sweep-geometry","sweep-transient") for r in read(w/(m+".csv"))]
assert len(rows)==75 and sum(int(r['steps']) for r in rows)==15000
for k in ("max_node","max_region","max_step","max_cumulative"):
    print(k, max(float(r[k]) for r in rows),max(float(r[k]) for r in rows if r['method']=='sweep-transient'))
(d/"balance.csv").write_text(table(rows))
PY
```

[全配置回归命令](variable.md#工程回归)继续使用本页的 `b`。后续优先检验跨日的单次迭代成本漂移，并用新初温检查能量占比相近而频谱不同的反例。
