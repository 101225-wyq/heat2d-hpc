# 串行 PCG 如何根据强连接选择预条件器

**H117～H118 · 2026-12-29 · `815b080`**　新增可选的 `adaptive`。9 组新布局中 7 组选中实测最快固定候选。每组取 18 轮整次求解耗时的中位数，这 9 个中位数相加为 798.81 ms。若所有网格统一用一个候选，最好的三节点分块为 1,036.38 ms。按这组算例各运行一次的口径，自适应节省 **22.9%**。逐组事后挑选最快固定方法为 766.55 ms，自适应高 4.2%。最差单组高 41.1%，默认仍保留 Jacobi。

![选择结果、实测最快固定方案、迭代和选型成本](../evidence/selector/comparison.png)

本页记录 V1。自 H119 起，`adaptive` 使用[新的双阈值和首扫判据](tune.md)。材料入口用 `adaptive-v1`、基准入口用 `select-v1` 复现本页，历史六法 CSV 中的名称仍保留为 `adaptive`。

## 先选一次，再执行 32 个物理步

[接口](../include/heat2d/implicit.hpp)提供 `Preconditioner::adaptive`。在[后向 Euler 推进](../src/implicit.cpp)中装配 $A=M+\Delta t K$，消除已知温度后，从[自由度矩阵](../src/implicit_system.cpp)上三角的相邻连接收集面热导。相邻列之间每条面的 $-A_{pq}=\Delta t G_{pq}$ 相加，得到一条竖直切线的 x 向权重。相邻行同理得到 y 向权重。只看自由节点间的传导，定温消元和 Robin 损失仍保留在完整方程中。

[选型函数](../src/preconditioner_selection.hpp)对两个方向分别执行以下步骤。

1. 设某轴有 $m$ 条切线，在权重副本上用 `std::nth_element` 取得升序下标 $\lfloor(m-1)/2\rfloor$ 的较低中位数。原权重保留空间顺序。轴上没有切线时计数为零。
2. 达到本轴中位数 **8 倍**的切线视为强连接。以原顺序求总数 $C$ 和最长连续条数 $L$。共同的 $\Delta t$ 在相对比较中抵消。阈值是本轮预设的工程假设，未根据新布局耗时调参。
3. 取 $L_{max}=\max(L_x,L_y)$，按下表选一种方法。时间推进前只构建选中方法的因子。选中分块时[复用同一份切线权重](../src/tile_partition.hpp)，无需第二次扫描 CSR。

| 连接分布 | 选定方法 | 理由 |
|---|---|---|
| 无强连接或全部孤立 | `block-auto` | 每轴最多两节点能覆盖孤立强边，块内计算较便宜 |
| 最长连续两条 | `block-var` | 两条强边共用一个节点，需三个节点才能放进同一组 |
| 最长至少三条 | `line-xyx` 或 `line-yxy` | 至少四个节点，三节点块必有切口。优先在 $(L,C)$ 按字典序较大的轴上扫两次，完全相同取 y |

候选来自[两节点分块](pair.md)、[三节点分块](variable.md)和[对称双向扫线](dual.md)。预条件器只由当前静态矩阵决定，在同一次推进及每次 PCG 内固定，继续使用各候选原有的对称正定作用。时间复杂度为一次 $O(\mathrm{nnz})$ 扫描和平均 $O(n_x+n_y)$ 的轴向统计，临时存储 $O(n_x+n_y)$。没有在运行中试算四个候选。

**适用边界**　只有少数切线变强时，中位数能代表普通切线。强区超过半轴、材料异常集中于个别行或热容量主导时，这个代理量可能失效。变换几何和温度场后，平局仍取 y，故不要求选型编号随坐标严格交换，要求物理解一致。可对照 [PyAMG v5.3.0 的逐行强连接定义](https://github.com/pyamg/pyamg/blob/v5.3.0/pyamg/strength.py#L114-L138)和 [CSR 内核入口](https://github.com/pyamg/pyamg/blob/v5.3.0/pyamg/strength.py#L219-L244)。其经典判据以同一矩阵行的最大非对角元作参照，Heat2D 需要沿轴保留切线的相对位置。仅阅读 [MIT 许可源码](https://github.com/pyamg/pyamg/blob/v5.3.0/LICENSE.txt)，没有复制或引入依赖。

## 逐组对照

每轴 $n$ 个区间，$n+1$ 个节点。短段长度为 $1/(nr)$，余长等分。除 weak-pair 用 $r=4$、40×40 用 $r=32$ 外，其余均取 64。前三组沿用上轮布局，作为已有参考。后九组在计时前固定，未用其结果改规则。[算例定义](../tools/pair_layout.hpp)与[批次列表](../scripts/selector_run.py)分别记录间距和参数。

对于新布局令 $a=n/4$，$b=n-1-a$，下标从 0 开始。scattered 在两轴的 $a,b$ 加密。off-pair 和 weak-pair 在 x 的 $a,a+1$ 与 y 的 $b-1,b$ 加密。x-chain 在 x 从 $a$ 起连续三段，y 保持分散，y-chain 反之。two-pairs 在每轴保留两处相邻短段，four-chain 把同样四条短段连在一起。x-extra 在两轴各连续三段的基础上仅给 x 增加第 $b$ 段。

### 固定方法与自动选择

每格为 **32 步总迭代数 / 整次总耗时中位数（ms）**。同一行采用相同初温、网格、时间步长和精度门槛。无预条件解用于核验，完整数据见[六方案汇总](../evidence/selector/summary.csv)。

| n 与布局 | block-auto | block-var | line-xyx | line-yxy | adaptive |
|---|---:|---:|---:|---:|---:|
| 24 inner-odd | 480 / 31.68 | 416 / 32.32 | 384 / 71.70 | 384 / 66.72 | 480 / 31.64 |
| 24 adjacent | 1,594 / 104.74 | 448 / 35.68 | 400 / 77.26 | 398 / 69.82 | 448 / 35.47 |
| 24 triple | 1,607 / 99.30 | 1,484 / 109.05 | 398 / 68.35 | 391 / 64.16 | 391 / 64.13 |
| 28 scattered | 576 / 53.25 | 480 / 54.84 | 448 / 115.68 | 448 / 110.32 | 576 / 55.57 |
| 28 off-pair | 1,947 / 170.44 | 523 / 49.90 | 480 / 109.90 | 480 / 113.25 | 523 / 53.44 |
| 28 x-chain | 1,728 / 138.66 | 1,570 / 152.63 | 448 / 102.65 | 479 / 109.45 | 448 / 101.64 |
| 28 y-chain | 1,723 / 137.90 | 1,566 / 150.59 | 480 / 107.71 | 448 / 95.14 | 448 / 95.69 |
| 28 two-pairs | 1,896 / 168.88 | 512 / 54.82 | 512 / 129.24 | 512 / 123.37 | 512 / 55.02 |
| 28 four-chain | 2,345 / 198.30 | 1,755 / 183.20 | 460 / 114.60 | 477 / 109.35 | 477 / 108.57 |
| 28 x-extra | 2,080 / 188.43 | 1,952 / 208.10 | 512 / 126.72 | 523 / 119.14 | 512 / 124.13 |
| 28 weak-pair | 848 / 67.39 | 512 / 47.67 | 320 / 72.31 | 332 / 70.77 | 848 / 67.28 |
| 40 off-pair | 2,323 / 365.51 | 704 / 134.62 | 576 / 273.54 | 576 / 251.12 | 704 / 137.47 |

### 选型成本与总耗时

`ImplicitReport` 报告 `chosen` 以及各轴的 `strong_x`、`strong_y`、`run_x`、`run_y`。用同一单调时钟在每次调用内记录 `selection_ns`（提取面权和判断）与其中的 `decision_ns`（取中位数、统计连续段和判断）。固定方法不执行选择，这些计时和统计为零。分块本来就需要提取面权，所以完整选择计时含有与固定分块共享的工作。两个时间都已计入准备和总耗时，不能再次相加。

| n 与布局 | 每轴强边数 x/y | 最长 x/y | 选定 | 最快固定 | 仅判断 µs | 完整选择中位 / P90 µs | 总中位 / P90 ms | 相对最快固定 |
|---|---:|---:|---|---|---:|---:|---:|---:|
| 24 inner-odd | 1/1 | 1/1 | block-auto | block-auto | 2.42 | 13.24 / 19.37 | 31.64 / 34.12 | -0.14% |
| 24 adjacent | 2/2 | 2/2 | block-var | block-var | 2.62 | 13.97 / 19.45 | 35.47 / 46.59 | -0.60% |
| 24 triple | 3/3 | 3/3 | line-yxy | line-yxy | 3.07 | 13.48 / 14.70 | 64.13 / 75.43 | -0.04% |
| 28 scattered | 2/2 | 1/1 | block-auto | block-auto | 2.52 | 15.91 / 23.21 | 55.57 / 62.52 | +4.35% |
| 28 off-pair | 2/2 | 2/2 | block-var | block-var | 2.79 | 16.40 / 23.41 | 53.44 / 66.08 | +7.10% |
| 28 x-chain | 3/2 | 3/1 | line-xyx | line-xyx | 2.83 | 16.23 / 17.11 | 101.64 / 141.87 | -0.98% |
| 28 y-chain | 2/3 | 1/3 | line-yxy | line-yxy | 2.82 | 16.48 / 23.77 | 95.69 / 119.20 | +0.58% |
| 28 two-pairs | 4/4 | 2/2 | block-var | block-var | 2.87 | 16.48 / 23.67 | 55.02 / 62.11 | +0.37% |
| 28 four-chain | 4/4 | 4/4 | line-yxy | line-yxy | 3.33 | 17.91 / 26.11 | 108.57 / 137.03 | -0.71% |
| 28 x-extra | 4/3 | 3/3 | line-xyx | line-yxy | 2.85 | 16.32 / 29.46 | 124.13 / 145.51 | +4.18% |
| 28 weak-pair | 0/0 | 0/0 | block-auto | block-var | 2.43 | 15.87 / 16.20 | 67.28 / 72.05 | +41.13% |
| 40 off-pair | 2/2 | 2/2 | block-var | block-var | 3.57 | 30.16 / 69.02 | 137.47 / 154.56 | +2.12% |

各组选择中位数为 13.24～30.16 µs，仅判断为 2.42～3.57 µs。完整选择中位数占总中位数的 0.013%～0.042%。较短的推进、频繁重装配或更大网格需要重新测量。

**如何解释差距**

- **相同数量，不同分布**　28×28 的 scattered 和 off-pair 每轴各两条强边。分散时选择两节点块，相邻时选择三节点块。后者相对固定两节点分块从 170.44 降至 53.44 ms。把每轴四条强边从两对合成连续四条时，规则从三节点块切换到对称扫线，两组均选中最快固定候选。
- **阈值漏判**　weak-pair 两处短段的切线权重约为普通切线的 $110/26=4.23$ 倍。未达阈值后选了两节点块，848 次、67.28 ms，固定三节点块只需 512 次、47.67 ms。自动方案 18 轮全部落后。相差约 19.61 ms，选择本身仅约 0.016 ms。这是本批最大损失。
- **首扫方向**　x-extra 两轴最长都是三条，x 多一条孤立强边，选了 `line-xyx`。两种固定扫线分别迭代 512、523 次，扣除准备后每次约 246.79、226.92 µs。迭代较少的 x 首扫仅赢 5/18 轮。该平均成本还含矩阵向量乘、向量更新及残差检查，无法单独归因为缓存。
- **计时波动**　选中最快候选也可能与它有耗时差。28×28 off-pair 中两者同为 523 次，自动与手工的中位数相差 3.54 ms，逐轮相减再取中位数仅 +0.53 ms。二者均远大于直接测得的 16.40 µs。负差同样不代表选型加速了已选方法。仅一次平衡批次，未验证跨机器或不同负载下的排序。

## 精度与热量验证

采用[三模态余弦解析解](dual.md#怎样保证同精度)，单位方形四壁绝热，导热系数和体积热容为 1，均匀热源 0.25。$\Delta t=1/2048$，终点 $1/64$，应增热 0.00390625。每步最多 2,000 次 PCG，收敛时重算 $b-Au$。同一网格六种方法的终点最大误差极差小于 $1.44\times10^{-12}$。

| 原向审计指标 | 六法峰值约 | 自动方案峰值约 | 验收上限 |
|---|---:|---:|---:|
| 连续解终点最大温差 | 0.00299776 | 0.00299776 | 0.003 |
| 真实相对残差 | 9.995×10⁻¹⁴ | 9.922×10⁻¹⁴ | 10⁻¹³ |
| 两层与独立离散解温差 | 2.89×10⁻¹¹ | 2.87×10⁻¹¹ | 10⁻⁹ |
| 两层与无预条件解温差 | 2.96×10⁻¹² | 2.42×10⁻¹² | 10⁻⁹ |
| 两层转置温差 | 2.57×10⁻¹² | 2.57×10⁻¹² | 10⁻⁹ |
| 单步节点热量差 | 2.23×10⁻¹⁵ | 1.93×10⁻¹⁵ | 10⁻¹² |
| 单步半域热量差 | 1.32×10⁻¹⁴ | 1.20×10⁻¹⁴ | 10⁻¹² |
| 单步全域热量差 | 2.19×10⁻¹⁴ | 1.29×10⁻¹⁴ | 10⁻¹² |
| 累计全域热量差 | 5.34×10⁻¹³ | 2.93×10⁻¹³ | 10⁻¹¹ |

- [独立脚本](../scripts/selector_verify.py)根据网格间距重建两轴质量加权特征模态及第 31、32 步离散解。[统计脚本](../scripts/selector_report.py)利用均质单位截面下的 $1/d_j$ 独立预测强连接与选型。12 组中自动与对应固定方法的两层温度场、[每步迭代和残差](../evidence/selector/history.csv)完全一致。
- [热量审计](../tools/accuracy_case.hpp)按新层面通量核算节点、上下及左右半域和全域，累计另算 $H^n-H^0-0.25t_n$。原向和转置分别审计 2,304 步，转置时交换坐标、温度和固定扫线方向，自动方法重新选择。
- [单元测试](../tests/selector_tests.cpp)包含 15 个判据算例与一步迭代超限后的双缓冲保护。覆盖阈值等号、偶数样本取较低中位数、材料跳变、定温消元、Robin、单行、单列及单点。
- [稠密直接解](../tests/implicit_reference.py)共 11 法 ×（81 种 D/N/R 组合 × 4 个状态 + 零右端）= 3,575 次，另查七对转置。线性容差 $10^{-12}$，峰值温差约 $2.91\times10^{-11}$，自动方案 $2.18\times10^{-11}$，均小于 $2\times10^{-10}$。
- [多材料热量收支](../evidence/selector/balance.csv)另以 $10^{-15}$ 容差检查绝热、绝热加源、NRRN、DRNR、DNDR，含 L 形材料界面、正负热源和维持定温所需的外热量。11 法各 5 组 200 步，共 11,000 步。最大累计差低于 $9.17\times10^{-13}$，自动方案低于 $4.76\times10^{-13}$。分步重启与批量推进的两层结果一致。

## 计时与复现

WSL2 Ubuntu 24.04，AMD Ryzen 9 8945HX，GCC 13.3，逻辑 CPU 8，单进程单线程，未锁频。[计时器](../tools/accuracy_measure.hpp)用 `steady_clock` 包含装配、选型、分解、32 步推进和析构，排除初温复制、独立审计及 I/O。每次计时后核对选型、统计量、迭代、残差和两层温度场。每种方法预热一次，三组 Williams 六轮轮换，每个位置和每种轮内有向相邻组合各出现三次。P90 取升序第 17 个样本。12 组共 [1,296 次正式计时](../evidence/selector/samples.csv)。

[汇总](../evidence/selector/summary.csv)中 `speedup` 和 `wins` 统一对比 `block-auto`。`best_fixed` 从四个固定候选的中位数中取最小值，排除无预条件和自动方法。`gap_pct` 为相对该值的耗时增幅，`paired_delta_ms` 为同轮自动减所选固定方法的中位数。选择成本来自程序内时间戳。负差说明两个独立计时样本有波动。

### 快速验证

从仓库根目录执行。自动选型只影响隐式求解。材料 CLI 保留原有 CSV 和标准错误格式，两层材料示例应报告 12 个自由节点、46 个非零元、总迭代 110 次和单步峰值 11 次。查看实际选型请用 `heat2d_direction select-v1` 或 C++ 报告。参数依次为布局、两轴区间数、两轴压缩倍数、步数、温差上限、相对容差和轮数。0 仅审计与预热，正式轮数须为 6 的倍数。

```bash
b=build-select
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j5
ctest --test-dir "$b" --no-tests=error --output-on-failure -j5
"$b/heat2d_material" implicit examples/two_layer.csv 10 0.04 D:100 D:20 N:0 N:0 \
  1e-13 2000 adaptive-v1 > "$b/selected.csv"
"$b/heat2d_direction" select-v1 off-pair 28 28 64 64 32 .003 1e-13 0
"$b/material_balance" implicit adaptive-v1
python3 -B scripts/selector_report.py --data evidence/selector
python3 -B tests/selector_records.py
```

### 重新计时并独立核验

常规回放只依赖 Python 3.9+ 标准库。重新核验两层场和生成图使用 Python 3.12.3、NumPy 2.5.5 和 Matplotlib 3.11.2。先用 `taskset -pc $$` 查看可用 CPU，必要时换掉 8。新建目录保留原始场，避免覆盖存档。

```bash
PY="$HOME/.venvs/science/bin/python"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d "$b/select.XXXXXX")
python3 -B scripts/selector_run.py --exe "$b/heat2d_direction" --out "$work/raw" --cpu 8
"$PY" -B scripts/selector_verify.py --raw "$work/raw" --out "$work/report"
python3 -B scripts/selector_report.py --data "$work/report"
"$PY" -B scripts/selector_plot.py --data "$work/report/summary.csv" --out "$work/report/comparison.png"
python3 -B tests/implicit_reference.py "$b/heat2d_material"
for m in none jacobi line-x line-y line-add line-xyx line-yxy block-xy block-auto block-var adaptive-v1
do
  "$b/material_balance" implicit "$m" > "$work/$m.csv" || exit 1
done
python3 -B - "$work" <<'PY'
from pathlib import Path
import sys
sys.path.insert(0, 'scripts')
from pair_report import VAR_METHODS, read, table
w = Path(sys.argv[1])
rows = [dict(method=m, **r) for m in (*VAR_METHODS, "adaptive") for r in read(w/(('adaptive-v1' if m=='adaptive' else m)+'.csv'))]
(w/'report'/'balance.csv').write_text(table(rows))
PY
```

[工程回归命令](variable.md#工程回归)沿用上一轮的配置，使用本页的 `b` 即可。当前干净构建、校验和及回放结果见[验证日志](../evidence/selector/validation.log)。OpenMP 和 MPI 测试覆盖既有功能，本轮仅对串行 PCG 计时。下一轮可先固定一组弱加密倍率和偏心位置，对照阈值敏感性，再用独立布置验证修改后的规则。
