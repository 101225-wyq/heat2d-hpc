# Heat2D · 二维非稳态热传导求解器

[英文主页](../README.md) · [中文主页](../README.zh-CN.md) · [示例](examples.md) · [测试配置](ci.md) · [MPI 不可变算子](material-operator.md)

本页保留原长篇技术说明与实验命令。请从当前源码根目录执行，并将旧示例中的 `~/.venvs/science/bin/python` 换成本机已安装所需依赖的 Python。早期日志中的测试数对应当时的版本。

本仓库从独立快照开始，旧提交号仅用于标识实验来源。当前构建、验证、示例和存档回放均可离线完成。重新采集特定历史版本的对照需要当时的源码，详见[复现范围](evidence.md#snapshot-scope)。

![Heat2D 的 129 × 129 节点正弦算例，曲面高度表示无量纲温度](../docs/figures/heat2d.svg)

**同一个五点差分，怎样确认算对了，又怎样证明并行优化有效？** Heat2D 用 C++17 实现串行、OpenMP、MPI 和 MPI + OpenMP 求解，提供解析解验证、缓存与 SIMD 对照、固定 CPU 的强扩展实测，以及可离线重算的原始记录。

[两页技术报告](../output/pdf/Heat2D.pdf) · [三分钟演示与讲稿](../docs/interview.md) · [复现手册](../docs/reproduce.md) · [串并行性能](../docs/unified.md) · [MPI 重叠实验](../docs/overlap.md)

## 先跑一个能手算的例子

在项目根目录运行。串行只需支持 C++17 的编译器、CMake ≥3.22 和 Ninja。以下命令在 Ubuntu 24.04 与 G++ 13.3 验证。

```bash
cmake -S . -B build-serial -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build-serial -j 4
ctest --test-dir build-serial --output-on-failure --no-tests=error
build-serial/heat2d_solve pulse 4 1 0.0078125
build-serial/heat2d_solve verify build-serial/validation
cat build-serial/validation/convergence.csv
```

`pulse` 后依次是每轴区间数、步数和 Δt。4 个区间有 5 个节点。初始中心温度为 1，一步后应为 **0.5**，四邻各 **0.125**，其余点为 0。[对照 CSV](../evidence/pulse.csv) 给出全部 25 个节点。换成 Δt = 0.02 会触发稳定性检查并以非零状态退出。

`verify` 以 sin(πx) sin(πy) 为初值，与解析解逐点比较。每轴区间数从 16 加密到 128，终止时刻固定为 1/64。最细网格最大绝对误差为 **5.68705 × 10⁻⁶**，末阶 **2.00016**。这是 Δt = h²/8 下的联合细化结果，时间方向使用一阶前向 Euler。

![正弦模态误差与二阶参考线，以及最细网格的温度分布](../evidence/verification.png)

## 串行 Neumann 边界

在同一初始热脉冲下对比四边绝热和左壁持续供热。四个数依次是左、右、下、上边的外法向温度导数，正值表示热量进入区域。固定时间步长 h²/8。见[边界离散与收敛验证](../docs/neumann.md)、[温度场对照图](../evidence/neumann/neumann.png)和[热量收支](../evidence/neumann/balance.csv)。

```bash
build-serial/heat2d_neumann pulse 32 32 0 0 0 0 >build-serial/insulated.csv
build-serial/heat2d_neumann pulse 32 32 0.25 0 0 0 >build-serial/heated.csv
build-serial/heat2d_neumann verify
```

## 串行 Robin 对流换热

壁温随时间演化。每条边指定一组换热系数和流体温度，系数为零时绝热。先用 `limit` 计算包含角点换热的步长上限，再用 `uniform` 从均温场推进。四边顺序为左、右、下、上。下面的步长上限是 0.03125，初温 20 的左下角一步后降到 12.5。

```bash
build-serial/heat2d_robin limit 2 2 0 2 0
build-serial/heat2d_robin uniform 2 1 0.03125 20 2 0 0 0 2 10 0 0
build-serial/heat2d_robin verify
```

[显式步长推导与复现](../docs/robin.md) · [温度场与收敛图](../evidence/robin/robin.png) · [逐步热量核验汇总](../evidence/robin/balance.csv) · [独立控制体核验](../evidence/robin/independent.csv)

## 混合边界

左壁恒温、右壁对流、下壁指定外法向温度梯度、上壁对流。四个参数按左、右、下、上排列。下面 3×3 个节点的第一步可手算核对，左侧两个角保持 40，右下角为 15.5，右上角为 12.5。相邻恒温边必须给出相同的角点温度。

```bash
build-serial/heat2d_mixed limit 2 D:40 R:2:0 N:4 R:2:10
build-serial/heat2d_mixed uniform 2 1 0.03125 20 D:40 R:2:0 N:4 R:2:10
build-serial/heat2d_mixed verify
build-serial/mixed_balance
```

[角点、步长与热量推导](../docs/mixed.md) · [温度场和收敛图](../evidence/mixed/mixed.png) · [81 种排列的矩阵对照](../evidence/mixed/independent.csv) · [恒温端收支](../evidence/mixed/balance.csv)

## 非均匀网格与局部加密

左壁突然升温，温度在近壁处变化最快。固定 32 × 16 个区间、64 步，在 4,097 个相同位置对比插值温度与解析解。均匀网格最大误差为 3.464，左壁加密降至 0.619，右壁加密升至 8.664。加密也会缩小显式时间步上限。[实验图](../evidence/nonuniform/refinement.png) · [守恒离散、稳定性与复现](../docs/nonuniform.md)

```bash
build-serial/heat2d_nonuniform limit 32 16 0.75 0 D:100 D:0 N:0 N:0
build-serial/heat2d_nonuniform uniform 32 16 0.75 0 64 0.0000152587890625 0 D:100 D:0 N:0 N:0 > build-serial/wall.csv
build-serial/heat2d_nonuniform verify
build-serial/nonuniform_balance
```

这里的 `uniform` 表示初温处处相同。两个区间数之后的参数控制 x、y 方向的节点分布，正值向左或向下加密，负值向右或向上加密，0 表示等距。

[非均匀网格的独立 OpenMP 和 MPI 入口](../docs/nonuniform-parallel.md)分别为 `heat2d_nonuniform_omp` 和 `heat2d_nonuniform_mpi`。4 种线程数、5 种进程数共 16,290 次双层温度对照，最大差为 0。另逐步核算其中 9,000 步的分区及全域热量。[热量表](../evidence/nonuniform-parallel/balance.csv)含单行分区和非零跨区热流。

[非均匀网格统一性能对照](../docs/nonuniform-scale.md) · [三种实现的中位耗时与 P90](../evidence/nonuniform-scale/performance.png) · [屏障与通信分段](../evidence/nonuniform-scale/phases.png)

固定 96 步、同一组 CPU，在 65²、257²、1025² 节点上，连续存放左右权重并分开处理内点使中位耗时降低 47.34%～67.22%。新建构建目录默认使用 `HEAT2D_NONUNIFORM_PACKED=ON`。MPI 减少全局异常检查后，部分等待转到相邻行交换，收益随规模变化，`HEAT2D_NONUNIFORM_BATCH` 默认关闭。

### 非均匀网格的 MPI + OpenMP 混合推进

[混合接口与四核实测](../docs/nonuniform-hybrid.md) · [中位耗时与 P90](../evidence/nonuniform-hybrid/performance.png) · [分段耗时](../evidence/nonuniform-hybrid/phases.png) · [单线程屏障实验](../evidence/nonuniform-hybrid/single/comparison.csv)

同时启用 MPI 和 OpenMP 后，可用 `OMP_NUM_THREADS=2 mpiexec --bind-to none -n 2 build-hybrid/heat2d_nonuniform_hybrid verify` 复核解析解。1×4、2×2、4×1 和 4×2 共 7,240 次双层温度对照，最大差为 0。单机四核推进 96 步，独立 OpenMP 在 65²、257² 和 1025² 节点上都取得最低中位耗时和 P90。混合 4×1 跳过单线程屏障后，小网格中位耗时降低 22.30%，较大网格的 P90 出现退步，`HEAT2D_NONUNIFORM_SKIP_SOLO_BARRIERS` 默认关闭。

## 多材料导热与体积热源

[串行材料场入口](../docs/material.md) · [两层平板算例](../examples/two_layer.csv) · [温度剖面和收敛图](../evidence/material/verification.png) · [热量收支](../evidence/material/balance.csv)

`heat2d_material` 从 CSV 读取各节点的坐标、导热系数、体积热容、热源和初温，沿用四边混合条件。物性随空间变化，界面位于相邻节点的中点，按两个半间距热阻串联计算面热流。[显式并行入口](../docs/material-parallel.md) `heat2d_material_omp` 和 `heat2d_material_mpi` 读取同一份 CSV，支持 `limit` 和 `solve`。隐式 PCG 仍为串行。

[四核性能图](../evidence/material-parallel/performance.png) · [界面解析解](../evidence/material-parallel/interface.csv) · [实测规模热量收支](../evidence/material-parallel/scale.csv) · [验证记录](../evidence/material-parallel/validation.log)

界面与 MPI 切口重合、错开一行或垂直穿过时，18 组解析算例三种实现的输出逐字节一致。WSL2 单机 64²～1024² 节点、每次 48 步，含装配和 MPI 分发收集，OpenMP 4 线程与 MPI 4 进程的中位加速比分别为 3.05～3.57 倍、2.39～3.17 倍。

```bash
build-serial/heat2d_material limit examples/two_layer.csv D:100 D:20 N:0 N:0
build-serial/heat2d_material solve examples/two_layer.csv 100 0.002 D:100 D:20 N:0 N:0 > build-serial/step100.csv
```

双层瞬态与二维连续变物性算例的最大误差阶分别为 1.992 和 1.999，导热系数相差 1,000 倍的稳态热流相对误差低于 10⁻¹²。[复现和验收记录](../evidence/material/validation.log)

[MPI 负载与归约分析](../docs/material-reduce.md) · [四策略实测图](../evidence/material-reduce/performance.png) · [逐进程统计](../evidence/material-reduce/workers.csv) · [回归记录](../evidence/material-reduce/validation.log)

`heat2d_material_mpi solve` 可在四边条件后追加 `base`（默认）、`batch`、`compact` 或 `both`。建议先试 `compact`。本机同为 4 进程、48 步，六种输入相比原 MPI 中位加速 1.39～2.18 倍，P90 全部下降。只把归约从每步一次改为每 8 步一次，会把部分等待移到邻接交换。

[MPI 物理端行与装配复用](../docs/material-wall.md) · [六方案实测图](../evidence/material-wall/performance.png) · [回归记录](../evidence/material-wall/validation.log)

在 `compact` 基础上可选 `wall`（物理端行紧凑计算）、`reuse`（复用装配）或 `wall-reuse`（两项合用）。同一个 `MixedSlab` 上连续调用四次、每次 12 步，固定网格、物性、四边与步长时，两项合用相对四次 `compact` 中位加速 2.27～2.49 倍。单次 CLI 运行没有跨调用复用，1024² 连续 48 步时只换端行的中位耗时反而上升 1.36%～3.72%。

## 后向 Euler 隐式推进

沿用同一份材料 CSV，切换到串行 [Backward Euler 与 Jacobi-PCG](../docs/implicit.md)。下面用显式上限约 10.6 倍的步长推进 10 步。温度场写入 CSV，终端显示迭代数及重算的最大相对残差。

```bash
build-serial/heat2d_material implicit examples/two_layer.csv 10 0.04 D:100 D:20 N:0 N:0 > build-serial/implicit.csv
ctest --test-dir build-serial -R '^implicit_' --no-tests=error --output-on-failure
```

[固定网格实验](../evidence/implicit/verification.png)测得时间收敛阶 0.9975。步长过大仍会损失精度。默认线性容差为 10⁻¹²，[严格热量审计](../evidence/implicit/balance.csv)使用 10⁻¹⁵。[直接求解对照与复现记录](../evidence/implicit/validation.log)

## 显式和隐式在相同精度下谁更快

[相同精度对照](../docs/accuracy.md) · [三种预条件方案的加速比](../evidence/accuracy/speedup.png) · [实测汇总](../evidence/accuracy/summary.csv) · [完整验证](../evidence/accuracy/validation.log)

在本机的 24×16 区间绝热算例中，逐渐缩小靠左壁的第一段网格，保持终止时刻和热量预算一致。要求终温最大绝对误差相对显式相差不超过 5% 时，压缩 56 倍仍是显式略快，60 倍时水平线 PCG 更快，128 倍时达到 5.22×。交叉区间会随精度要求、网格和机器改变。

```bash
build-serial/heat2d_accuracy 24 16 4 8 0.01 1e-13 4 > build-serial/quick.csv
build-serial/heat2d_material implicit examples/two_layer.csv 10 0.04 D:100 D:20 N:0 N:0 1e-13 2000 line-x > build-serial/line.csv
python3 -B tests/accuracy_records.py
```

## x、y 和双向网格加密的预条件选择

[迭代、耗时与初温对照](../docs/direction.md) · [性能图](../evidence/direction/comparison.png) · [计时汇总](../evidence/direction/summary.csv) · [验证日志](../evidence/direction/validation.log)

串行后向 Euler 增加纵向线预条件 `line-y`。在 24×24 个区间、相同 32 步的算例中，首段仅沿 x 或 y 压缩 64 倍时，同向线预条件相对 Jacobi 分别加速 3.86× 和 5.07×。双向都压缩 64 倍时，初温分布会影响哪个方向迭代更少。默认保留 Jacobi。

```bash
build-serial/heat2d_material implicit examples/two_layer.csv 10 0.04 D:100 D:20 N:0 N:0 1e-13 2000 line-y > build-serial/vertical.csv
build-serial/heat2d_direction 24 24 1 64 32 0.003 1e-13 4 > build-serial/direction.csv
python3 -B tests/direction_records.py
```

## 双向强加密时的组合预条件器

[原理与复现](../docs/dual.md) · [迭代次数和总耗时](../evidence/dual/comparison.png) · [18 组实测](../evidence/dual/summary.csv) · [反向加密](../evidence/dual/alignment.csv) · [验证日志](../evidence/dual/validation.log)

新增 `line-add`、`line-xyx`、`line-yxy` 和 `block-xy`。在 48×48 个区间、两轴首段均压缩 64 倍、相同 32 步与精度要求下，较快的单向线法用了 1,621 次迭代和 546.54 ms。对称扫线 `line-yxy` 用 672 次和 485.28 ms，局部 2×2 节点块用 832 次和 226.83 ms。均为 16 轮的总耗时中位数。旋转网格和初温后，固定分块增至 3,751 次，对称扫线仍为 672 次。选用分块前应检查短间距是否跨块。

```bash
build-serial/heat2d_direction dual 24 24 64 64 32 0.003 1e-13 8 > build-serial/dual.csv
python3 -B tests/dual_records.py
```

## 根据面热导自动选择分块位置

[方法与复现](../docs/pair.md) · [布局性能图](../evidence/pair/comparison.png) · [九方案对照](../evidence/pair/summary.csv) · [实际配对](../evidence/pair/pairs.csv) · [验证日志](../evidence/pair/validation.log)

`block-auto` 在装配后按面热导选择相邻行列，整个推进期间复用。48×48 个区间、两轴末段压缩 64 倍时，固定块与自适应块的 32 步总迭代数分别为 3,751 和 832，18 轮中位总耗时为 1,007.61 和 232.55 ms。首端加密时两者均为 832 次，固定块略快。连续两段很短时两条强边共用一个节点，仍应对照线法。默认保留 Jacobi。

```bash
build-serial/heat2d_direction pair last 24 24 64 64 32 .003 1e-13 0 > build-serial/pair.csv
python3 -B scripts/pair_report.py --data evidence/pair
```

## 连续强加密下的可变块长

[算法与复现](../docs/variable.md) · [迭代与性能图](../evidence/var/comparison.png) · [十种方案实测](../evidence/var/summary.csv) · [分块与权重](../evidence/var/segments.csv) · [验证日志](../evidence/var/validation.log)

串行 PCG 新增 `block-var`，每轴按面热导分成 1～3 个节点一组。48×48 个区间，两轴中间连续两段均压缩 64 倍时，原 `block-auto` 和新方法在相同精度下分别迭代 3,136 和 785 次，32 步总耗时中位数为 756.74 和 235.59 ms，P90 为 866.42 和 274.50 ms。24×24 连续三段加密时，四个节点无法放进一个轴向块，双向扫线 `line-yxy` 更快。默认仍为 Jacobi。

```bash
build-serial/heat2d_direction var adjacent 24 24 64 64 32 .003 1e-13 0 > build-serial/var.csv
python3 -B scripts/pair_report.py --var --data evidence/var
```

## 按强连接的连续长度自动选择预条件器

[选型规则与复现](../docs/selector.md) · [选型结果图](../evidence/selector/comparison.png) · [计时汇总](../evidence/selector/summary.csv) · [热量收支](../evidence/selector/balance.csv) · [验证日志](../evidence/selector/validation.log)

首轮自动选型现通过 `adaptive-v1` 复现。根据自由节点之间的面热导选定两节点分块、三节点分块或一种对称双向扫线。每次推进只选一次，默认仍为 Jacobi。9 组新布局中有 7 组选中实测最快固定候选。各组 32 步总耗时中位数相加为 798.81 ms，相比统一用三节点分块少 22.9%。4 倍弱加密时误选，两节点分块使自动方案比最快固定候选慢 41.1%。

```bash
build-serial/heat2d_material implicit examples/two_layer.csv 10 0.04 D:100 D:20 N:0 N:0 \
  1e-13 2000 adaptive-v1 > build-serial/adaptive.csv
build-serial/heat2d_direction select-v1 off-pair 28 28 64 64 32 .003 1e-13 0 > build-serial/select.csv
python3 -B scripts/selector_report.py --data evidence/selector
```

## 弱加密阈值和扫线方向

[新版判据与复现](../docs/tune.md) · [新旧对比图](../evidence/tune/comparison.png) · [逐组计时](../evidence/tune/summary.csv) · [热量核算](../evidence/tune/balance.csv) · [验证日志](../evidence/tune/validation.log)

`adaptive` 现在用 2 倍轴向中位热导识别相邻强边，用 8 倍识别需要扫线的长段。旧规则可指定 `adaptive-v1`。原 28×28 的 4 倍弱加密算例从 848 降到 512 次迭代，28 轮中位总耗时从 73.52 降到 52.15 ms。6 组连续短段的 4 倍试验共赢 97/98 轮。扫线方向的收益随布局波动，默认仍用 Jacobi。

```bash
build-serial/heat2d_direction tune weak-pair 28 28 4 4 32 .003 1e-13 0 > build-serial/tune.csv
python3 -B scripts/tune_report.py --data evidence/tune
```

## 双向扫线成本预测

[模型与复现](../docs/cost.md) · [17 组对照图](../evidence/cost/comparison.png) · [两批配对数据](../evidence/cost/pairs.csv) · [验证日志](../evidence/cost/validation.log)

串行隐式法新增 `sweep-cost`。沿用 `adaptive` 的分块门槛，进入扫线后比较单位迭代成本与预计迭代数的乘积。原 `triple` 32/16 倍加密算例多迭代 6 次，两批中位总耗时都下降约 5%。14 组未参与标定的算例中位耗时合计降低 2.08%。偏心三连与四连仍有误判，默认继续用 Jacobi。

```bash
build-serial/heat2d_direction cost triple 28 28 32 16 32 .003 1e-13 0 > build-serial/cost.csv
python3 -B scripts/cost_report.py --data evidence/cost
python3 -B scripts/cost_repeat.py --data evidence/cost
```

## 强连接位置与连续长度

[试验与复现](../docs/geometry.md) · [198 组位置对照](../evidence/geometry/controls.png) · [五法计时](../evidence/geometry/comparison.png) · [验证日志](../evidence/geometry/validation.log)

串行隐式法可选 `sweep-geometry`。在标定范围内用位置和连续长度预测迭代降幅，域外沿用 `sweep-cost`。两个历史问题改为 X 首扫，三批各算例合计 80 轮，偏心三连和四连迭代数分别从 416 降至 384、480 降至 449，整次中位耗时降低 1.07% 和 0.64%。四连首批出现退步。14 组新组合中固定 YXY 合计仍略快，默认继续用 Jacobi。

```bash
build-serial/heat2d_direction geometry offset-chain 28 28 16 8 32 .003 1e-13 0 > build-serial/geometry.csv
python3 -B scripts/geometry_report.py --data evidence/geometry
python3 -B scripts/geometry_focus.py --data evidence/geometry
```

## 时间步、初温与 PCG 首扫方向

[试验与复现](../docs/transient.md) · [168 组收敛对照](../evidence/transient/controls.png) · [20 组实测](../evidence/transient/comparison.png) · [核验日志](../evidence/transient/validation.log)

串行隐式法可选 `sweep-transient`。在两类固定网格的临界成本附近，用时间步和初温梯度能量预测迭代比，其余沿用 `sweep-geometry`。主试验两批合并，较快方向命中 6 → 15 组，选择中位 23.79 → 34.52 µs，整次中位耗时合计降低 3.08%。两组历史算例仍受波动影响，固定 YXY 的合计时间略低于新模型。默认 Jacobi 不变。

```bash
build-serial/heat2d_direction transient mix four-chain 32 32 26 16 32 .003 1e-13 0 > build-serial/transient.csv
python3 -B scripts/transient_fit.py
python3 -B scripts/transient_report.py
```

## 并行验证和现场演示

另需 OpenMP、Open MPI 开发文件和启动器、Python ≥3.10。用普通用户运行。完整回归包含 5 进程的材料和非均匀网格测试。机器进程槽不足时可用[本地 CI 驱动](ci.md)的 `full` 配置做超额分配验证，性能测量应另选资源充足的环境。现场演示使用 2 线程和 3 进程。

```bash
cmake -S . -B build-par -G Ninja -DCMAKE_BUILD_TYPE=Release -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON
cmake --build build-par -j 4
ctest --test-dir build-par --output-on-failure --no-tests=error
python3 -B scripts/demo.py build-par
```

现场脚本检查脉冲、四档收敛和非整除分区的全场一致性。33 × 33 节点的 31 个内部行分为 11、10、10 行。容差为 10⁻¹²，本机两个并行后端相对串行的最大差都为 0。[查看输出](../evidence/v1/demo.txt) 或在浏览器打开下载后的 [离线 HTML 演示](../docs/interview.html)。

### OpenMP 或 MPI 推进混合边界

同一算例可用三个独立入口 `heat2d_mixed`、`heat2d_mixed_omp`、`heat2d_mixed_mpi` 运行。下例让 3 个 MPI 进程各拥有一行，包括两条物理边界。MPI 交换整行，左右壁节点也参与通信。两个并行命令均应得到右下角 15.5、右壁中点 15、右上角 12.5。

```bash
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE build-par/heat2d_mixed_omp uniform 2 1 0.03125 20 D:40 R:2:0 N:4 R:2:10
mpirun -n 3 build-par/heat2d_mixed_mpi uniform 2 1 0.03125 20 D:40 R:2:0 N:4 R:2:10
ctest --test-dir build-par -R '^mixed_' --no-tests=error --output-on-failure
```

[物理边界、进程交界与热量核验](../docs/mixed-parallel.md) · [四种边界的并行实测](../evidence/mixed-parallel/performance.png) · [288 次计时](../evidence/mixed-parallel/records.csv) · [故意漏传壁温的对照](../evidence/mixed-parallel/halo.csv)

### MPI + OpenMP 推进混合边界

同时开启 `HEAT2D_MPI` 和 `HEAT2D_OPENMP` 后可用 `heat2d_mixed_hybrid`。每个进程只由初始化 MPI 的主线程交换包含两侧壁温的完整旧行，进程内按连续行分给固定线程组。下例先复现上面的 3 行算例，再用 4 个进程各 2 个线程验证解析解。

```bash
OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE mpirun --bind-to none -n 3 build-par/heat2d_mixed_hybrid uniform 2 1 0.03125 20 D:40 R:2:0 N:4 R:2:10
OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE mpirun --bind-to none -n 4 build-par/heat2d_mixed_hybrid verify
ctest --test-dir build-par -R '^mixed_hybrid_' --no-tests=error --output-on-failure
```

固定 8 核、每轴 1024 个区间、96 步。左壁恒温的 DRNR 布局以 1 进程 × 8 线程的推进中位数最短（39.69 ms），旋转 90° 后的 RNDR 则以 8 进程 × 1 线程最短（35.18 ms）。这两个数字来自不同布局。看单次求解成本时还要计入分发与回收。

[通信、线程等待与热量收支](../docs/mixed-hybrid.md) · [五种布局实测图](../evidence/mixed-hybrid/performance.png) · [40 组汇总](../evidence/mixed-hybrid/summary.csv) · [逐线程明细](../evidence/mixed-hybrid/workers.csv)

### 混合边界的非阻塞 MPI 通信

默认 `blocking` 使用两次 `MPI_Sendrecv`。`split` 先投递非阻塞收发并立即等待。`overlap` 先更新不依赖邻居的行，等通信完成后再补依赖 Halo 的行。下例用 4 个进程各 2 个线程核对解析解。

```bash
OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE mpirun --bind-to none -n 4 build-par/heat2d_mixed_hybrid --exchange overlap verify
ctest --test-dir build-par -R '^mixed_(hybrid_|overlap_)' --output-on-failure --no-tests=error
```

固定 4×2、每轴 1024 个区间、96 步，36 组配对实测中，RNDR 的推进中位数由 27.33 降至 23.75 ms，P90 由 39.81 降至 36.51 ms。同一布局在 256 个区间时 P90 上升 12.76%。这里的阻塞基线与重叠版在同一批作业中重测。

[三模式设计与验证](../docs/mixed-overlap.md) · [性能图](../evidence/mixed-overlap/performance.png) · [分组统计](../evidence/mixed-overlap/summary.csv) · [36 个区组](../evidence/mixed-overlap/records.csv)

### 计算期间用 MPI_Test 推动通信

`--exchange poll --poll-rows K` 让每个进程的主线程算完 K 条独立行后检查未完成的请求。末段直接进入 `MPI_Waitall`，其他线程照常计算。以下命令复核解析解和四种通信模式。

```bash
OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE mpirun --bind-to none -n 4 build-par/heat2d_mixed_hybrid --exchange poll --poll-rows 1 verify
ctest --test-dir build-par -R '^mixed_(hybrid_|overlap_|progress_)' --output-on-failure --no-tests=error
```

早期版本 cc4eae7 在首末进程误选了发送请求槽位，[后续已修正并重测](../docs/mixed-light.md)。以下结果仅对应旧实现。4×2、96 步的两次独立验证中，每轴 1024 个区间的 DRNR 用 K=1，相对同批 `overlap` 的推进中位数分别下降 4.23% 和 3.03%，P90 分别下降 1.04% 和 8.57%。第二轮最终等待缩短约 31%，计入轮询后 MPI 调用总耗时升高 0.50%。256 个区间用 K=16 时，两种布局的 P90 相对 `overlap` 都有一轮退步。轮询保留为可选项，默认仍为 `blocking`。

[通信进展、热量核验与复现](../docs/mixed-progress.md) · [两轮对照图](../evidence/mixed-progress/confirm.png) · [均衡复测结果](../evidence/mixed-progress/repeat/summary.csv) · [逐步热量核验汇总](../evidence/mixed-progress/heat.csv)

### 限制轮询、只检测接收与批量检测

混合边界支持三种可选策略，沿用 `--poll-rows K`。`limited` 限制每步每进程至多检查一轮，`recv` 只检测接收，`some` 使用 `MPI_Testsome`。最终都等全部收发完成，再复用双缓冲。

```bash
OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE mpirun --bind-to none -n 4 build-par/heat2d_mixed_hybrid --exchange recv --poll-rows 1 verify
ctest --test-dir build-par -R '^mixed_(hybrid_|overlap_|progress_|light_)' --output-on-failure --no-tests=error
```

在 4×2、96 步、每轴 1024 区间的两种混合布局中，`recv` 相对修正后的 `poll` 在两轮实测中均缩短 MPI 用时（24.60%～28.79%）和推进中位数（8.32%～17.57%）。另跑 72 个小网格作业，256 区间 RNDR 的 P90 降低 8.10%，DRNR 则升高 5.20%。保留 `blocking` 默认，按实测选择策略。

[策略对照、端点修正与复现](../docs/mixed-light.md) · [两轮性能图](../evidence/mixed-light/comparison.png) · [小网格专场](../evidence/mixed-light/small/summary.csv) · [热量检查](../evidence/mixed-light/heat.csv)

### 小网格慢轮与一次步末屏障

`staged` 将接收、发送的剩余等待分开计时。`direct` 让主线程在接收完成后独自计算依赖 Halo 的边缘行，再等发送完成，每步只保留一次步末屏障。`shift` 在此基础上另移交最多四行独立计算。三者只检测接收请求。

```bash
OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE mpirun --bind-to none -n 4 build-par/heat2d_mixed_hybrid --exchange direct --poll-rows 16 verify
ctest --test-dir build-par -R '^mixed_(hybrid_|overlap_|progress_|light_|tail_)' --output-on-failure --no-tests=error
```

每轴 256 区间、4×2、96 步，DRNR 的 `direct` 相对 `recv` 在两轮各 72 个独立作业中，推进中位数分别降低 6.21%、9.86%，P90 分别降低 12.98%、5.91%。RNDR 的 P90 首轮上升 10.96%，复测基本持平，默认仍为 `blocking`。

[诊断、收支与复现](../docs/mixed-tail.md) · [性能图](../evidence/mixed-tail/comparison.png) · [复测分组](../evidence/mixed-tail/repeat/groups.csv) · [逐线程记录](../evidence/mixed-tail/repeat/workers.csv)

### 固定 direct 交换进程与线程的 CPU 绑定

每轴 256 区间、4×2、96 步，保持八个 CPU 和线程行数不变。352 个独立作业中，DRNR 的进程反序绑定三批 P90 分别降低 13.08%、23.33%、5.77%，中位数仅在最后一批改善。首末进程单独互换和只换它们的工作线程都出现退步，保留原绑定。每种绑定都逐步核对了热量收支。

```bash
python3 -B tests/mixed_pin_records.py -v
python3 -B scripts/mixed_pin_report.py evidence/mixed-pin/focus build-par/replay-focus --focus
```

[绑定顺序、归因限制与复现](../docs/mixed-pin.md) · [八种绑定对照图](../evidence/mixed-pin/comparison.png) · [定向对照](../evidence/mixed-pin/focus/summary.csv) · [验证日志](../evidence/mixed-pin/validation.log)

### 相邻进程之间的等待传播

固定 DRNR、direct、每轴 256 区间、4×2 和原始绑定，逐步记录 96 步的通信、计算和屏障。两轮原版慢组中，约 88%～90% 的接收等待发生在邻居进入同一步之前。实验选项 `--exchange direct-compact --poll-rows 16` 将上下壁的角点与中段分开计算。关闭全部追踪后，中位耗时降低 0.36%，P90 上升 5.22%，保留原版 direct。

```bash
python3 -B tests/mixed_wave_records.py -v
python3 -B scripts/mixed_wave_report.py evidence/mixed-wave build-par/replay-wave
```

[三跳实例、实测和复现](../docs/mixed-wave.md) · [时间线](../evidence/mixed-wave/comparison.png) · [独立无追踪对照](../evidence/mixed-wave/plain/summary.csv) · [验证日志](../evidence/mixed-wave/validation.log)

### 双线程的步末同步与慢轮起点

固定 DRNR、direct、每轴 256 区间、96 步和原始 4×2 绑定，逐步区分到达差、到齐后的共同等待和退出差。101 次原版首次三跳中，24 次以退出时差为主要特征。实验选项 `--exchange direct-pair --poll-rows 16` 让同一进程的两个线程互报完成步号。两批全程不追踪的中位耗时降低 7.46%、10.59%，P90 分别上升 0.41%、降低 7.41%。使用主动自旋，限专用核心实验，保留原版 direct。

```bash
python3 -B tests/mixed_barrier_records.py -v
python3 -B scripts/mixed_barrier_report.py evidence/mixed-barrier build-par/replay-barrier
```

[时间差分解、实测与复现](../docs/mixed-barrier.md) · [对照图](../evidence/mixed-barrier/comparison.png) · [干净重建复测](../evidence/mixed-barrier/confirm/summary.csv) · [验证日志](../evidence/mixed-barrier/validation.log)

### 独立计算段的 CPU 时间、调度事件与向量化

固定 DRNR、每轴 256 区间、96 步、原版 direct 和 4×2 绑定。492 个突增段中，WSL 可见的切出能解释其中 8 段至少一半的额外耗时。476 段线程 CPU 时间增加，用户态周期增幅不足，宿主机原因待查。完整采样使原版推进中位数增加约 106%～113%。可选 `--exchange direct-wide --poll-rows 16` 仅向量化独立行内点，保持原通信和屏障。两批无采样对照中位耗时降低 28.71%、32.67%，P90 降低 30.99%、25.93%。

```bash
python3 -B tests/mixed_cpu_records.py -v
python3 -B scripts/mixed_cpu_report.py evidence/mixed-cpu build-par/cpu-replay
```

[判别方法、采样开销与复现](../docs/mixed-cpu.md) · [对照图](../evidence/mixed-cpu/comparison.png) · [验证日志](../evidence/mixed-cpu/validation.log)

### 独立行突增与虚拟处理器调度

固定 DRNR、每轴 256 区间、96 步和原始 4×2 绑定，每 16 步采样一次。原版 direct 的 248 个突增段中，1 段有来宾抢占证据，1 段的用户态周期显著增加，246 段仍无法确认具体原因。Windows 计数器只能提供粗粒度旁证。可选 `--exchange direct-tuned --poll-rows 16` 保留原通信和屏障，将 AVX2 扩展到切口行内点并分开处理水平边中段和角点。两批无采样中位耗时相对 direct 降低 30.53%、35.22%，相对 direct-wide 降低 3.68%、7.17%，后一个对照的部分区间跨零。

```bash
python3 -B tests/mixed_irq_records.py -v
python3 -B scripts/mixed_irq_report.py evidence/mixed-irq build-par/irq-replay
```

[跨时钟分析、采样成本与重测命令](../docs/mixed-irq.md) · [对照图](../evidence/mixed-irq/comparison.png) · [验证日志](../evidence/mixed-irq/validation.log)

### 连续 16 步追踪与 MPI 发送顺序

固定 DRNR、257×257 节点、原 4×2 绑定、8/8 PairGate 和 K=16。新增 `direct-i8-o8-pair-in`、`-out`、`-down` 三种对照，改变 rank 1、2 先发给谁。内侧优先的 P90 首批降 5.63%、复测升 7.30%，三种方案的中位耗时与 P90 节省率区间均跨零，保留 `direct-i8-o8-pair` 原顺序。407 个首次越线窗口中，308 个能确认至少一个邻居已经开始接收等待计时，对应发送尚未发起。

```bash
python3 -B tests/mixed_onset_records.py -v
python3 -B scripts/mixed_onset_report.py evidence/mixed-onset build-par/onset-replay
```

[实测、归因边界与复现](../docs/mixed-onset.md) · [一次晚到的时间线](../evidence/mixed-onset/example.png) · [两批对照](../evidence/mixed-onset/comparison.png) · [验证日志](../evidence/mixed-onset/validation.log)

### 相邻步追踪与双线程步末同步

在 257×257 节点 DRNR、原 4×2 绑定、内外侧各移交 8 行、K=16 下，使用 `--exchange direct-i8-o8-pair --poll-rows 16` 复用双线程 PairGate。相对同一配额的 OpenMP 步末屏障，两批 96 步推进的中位耗时下降 10.06% 和 10.29%，P90 下降 11.30% 和 8.38%。9,120 对相邻步显示，局部两线程退出间隔缩短，跨进程起步差大部分早在上一步就已出现。另测 `direct-i8-o8-4-pair`，仅把 rank 3 的移交量减至 4 行，未见稳定优势。保留默认设置。

```bash
python3 -B tests/mixed_handoff_records.py -v
python3 -B scripts/mixed_handoff_report.py evidence/mixed-handoff build-par/handoff-replay
```

[原理、手算与复现](../docs/mixed-handoff.md) · [耗时与时差图](../evidence/mixed-handoff/comparison.png) · [验证日志](../evidence/mixed-handoff/validation.log)

### 追踪接收收齐与两线程到达，测试非对称移交

固定 257×257 节点 DRNR、原 4×2 绑定、内侧各移交 8 行及每次 576 次 MPI_Test。外侧按 rank 0 / rank 3 比较 0/0、4/4、8/8 和预定候选 8/4（`--exchange direct-i8-o8-4 --poll-rows 16`）。候选相对 8/8 的中位耗时首批降 0.74%、复测升 0.92%，P90 首批升 1.10%、复测降 3.21%，区间都跨零，保持默认。36,864 个进程步的独立采样显示，rank 3 同伴晚到量下降，但最晚收齐的变化大部分在主线程开始本步时已出现。

```bash
python3 -B tests/mixed_arrival_records.py -v
python3 -B scripts/mixed_arrival_report.py evidence/mixed-arrival build-par/arrival-replay
```

[时间线、归因限制与复现](../docs/mixed-arrival.md) · [对照图](../evidence/mixed-arrival/comparison.png) · [验证日志](../evidence/mixed-arrival/validation.log)

### 固定 MPI 轮询次数，分别调整内侧和外侧进程的负载

在 257×257 节点 DRNR、96 步、原始 4×2 绑核下，用 `--exchange direct-i8-o0 --poll-rows 16` 可将内侧进程主线程的 8 条独立行交给同伴，外侧不移交。i 与 o 分别可取 0、4、8。九组每次均调用 576 次 MPI_Test。筛选选出的 (8, 0) 相对 (8, 8) 在首批中位耗时降低 0.26%、P90 增加 5.33%，复测中位耗时增加 10.54%、P90 降低 1.34%。没有组合在两批都同时胜出，保留原默认。7,104 次求解的末两层与串行最大差为 0。

```bash
python3 -B tests/mixed_split_records.py -v
python3 -B scripts/mixed_split_report.py evidence/mixed-split build-par/split-replay
```

[九组耗时、负载分配与复现](../docs/mixed-split.md) · [两批对照图](../evidence/mixed-split/comparison.png) · [PMPI 审计](../evidence/mixed-split/poll.csv) · [验证日志](../evidence/mixed-split/validation.log)

### 切口行完成与线程屏障等待

固定 257 × 257 节点、DRNR、96 步与原始 4×2 绑核。每 8 步采样发现，切口行向量化减少的计算时间有时被接收等待抵消，优化水平边后内侧进程更常最后完成切口。新选项 `--exchange direct-balance --poll-rows 16` 在 direct-tuned 基础上把每个进程主线程的 8 条独立行移给同伴。两批无采样中位耗时降低 3.36%、4.75%，P90 降低 1.53%、2.81%。两批 P90 区间都跨零，保留原默认。6,400 次求解末两层与串行最大差 0。

```bash
python3 -B tests/mixed_cut_records.py -v
python3 -B scripts/mixed_cut_report.py evidence/mixed-cut build-par/cut-replay
```

[四种组合、等待分解与复现](../docs/mixed-cut.md) · [对照图](../evidence/mixed-cut/comparison.png) · [验证日志](../evidence/mixed-cut/validation.log)

### 切口行和水平边界各能省多少时间

固定 257 × 257 节点、DRNR、96 步、4×2 与原始绑核。以独立行已用 AVX2 的 `direct-wide` 为基线，新增 `direct-cut` 和 `direct-face` 分别打开切口行向量化和水平边中段优化。只开切口行时两批 P90 上升 1.60%、0.69%，只开水平边时下降 1.74%、4.61%。同时开启的 `direct-tuned` 中位数下降 4.53%、4.97%，P90 下降 11.56%、4.60%。两批中位数节省的 95% 区间都跨零，P90 交互项在复测中缩小。保留原默认。五版共 4,800 次求解的末两层与串行最大差为 0。

```bash
python3 -B tests/mixed_factor_records.py -v
python3 -B scripts/mixed_factor_report.py evidence/mixed-factor build-par/factor-replay
```

[五版对照、交互项与复现](../docs/mixed-factor.md) · [对照图](../evidence/mixed-factor/comparison.png) · [验证日志](../evidence/mixed-factor/validation.log)

### MPI + OpenMP 混合并行

同时启用两个后端会额外生成 `heat2d_hybrid`。以下算例把 3 个内部行交给 3 个进程，每个进程启动 2 个线程。一步后中心仍应为 0.5，上下两个邻点各为 0.125，分属不同进程。

```bash
mpirun --bind-to none -n 3 build-par/heat2d_hybrid --threads 2 pulse 4 1 0.0078125
mpirun --bind-to none -n 3 build-par/heat2d_hybrid --threads 2 verify
```

[同步顺序与固定 8 核对照](../docs/hybrid.md) · [混合推进](../src/mpi_hybrid.hpp) · [双时间层测试](../tests/hybrid_fields.cpp) · [重新计时与离线复算](../scripts/hybrid.py)

**通信与计算重叠**　默认 `baseline` 在主线程完成交换后同步。可用 `--schedule overlap` 让其余线程提前推进内行，或用 `--schedule split` 保持相同分行并等待。下面的命令验证 2 进程 × 4 线程的收敛性。实测性能请用[固定绑核的诊断脚本与报告](../docs/hybrid-wait.md)，其中记录了 3072² 的收益以及 1024²、4×2 的退步。

```bash
mpirun --bind-to none -n 2 build-par/heat2d_hybrid --threads 4 --schedule overlap verify
```

**缓存局部性与线程分工**　用 `--schedule alternating` 每步交替扫行，`weighted` 给调用 MPI 的主线程减负，`combined` 同时尝试两项。1024²、4×2、768 步时，组合版相对默认版在两批中位耗时分别减少 7.9% 和 6.6%。192 步时两批中位耗时均增加，故保留原默认值。见[8 种分工与退步分析](../docs/hybrid-balance.md)和[实测图](../evidence/hybrid-balance/balance.png)。

```bash
mpirun --bind-to none -n 4 build-par/heat2d_hybrid --threads 2 --schedule combined verify
python3 -B scripts/balance_report.py evidence/hybrid-balance build-par/replay --confirm
```

**初值生成与分发**　让各 MPI 进程按全局行号生成本地初值，并复用正弦值。相对上轮原始二进制，六例总耗时中位数从 3.799 s 降至 2.616 s，16 对均加快。见[旧版配对复测与三方案分析](../docs/hybrid-init.md)、[准备阶段分解图](../evidence/hybrid-init/init.png)和[逐对结果](../evidence/hybrid-init/confirm/pairs.csv)。

**批量求解**　固定 4 MPI × 2 OpenMP，从逐例启动改为一次启动顺序处理六个独立初值，含双层汇集与核验的中位总耗时从 7.809 s 降至 3.927 s。24 个区组均更快，主要收益来自减少作业启动与收尾开销。见[实验与复现](../docs/hybrid-batch.md)、[分段耗时图](../evidence/hybrid-batch/batch.png)与[独立 DST-I 验算](../tests/batch_modes.py)。

**热身成本**　固定 CPU 位置，复用 MPI 进程时额外热身六次，正式组 P90 下降 5.01%。计入热身本身后，独立启动和复用进程的 80 对测量全部变慢。保留直接执行。见[实验和复现](../docs/hybrid-warmup.md)、[三种计时范围](../evidence/hybrid-warmup/warmup.png)和[逐对记录](../evidence/hybrid-warmup/pairs.csv)。

**独立 MPI 作业与测试顺序**　每组六次求解，固定布局与动态换位在独立启动和复用进程下各做 64 对对照。独立启动时动态换位的 P90 降低 14.54%，复用时增加 1.62%。两种方式的中位耗时改善均不到 1%，保留原配置。见[实验与复现](../docs/hybrid-isolation.md)、[顺序对照图](../evidence/hybrid-isolation/isolation.png)和[强制换位后续测量](../evidence/hybrid-isolation/probe.csv)。

**连续慢轮后是否值得换位**　固定八步内核和 CPU 集合，把检测、换位和还原计入六次求解总耗时。连续两轮超过 100 ms 后交换主线程位置，独立复测只赢 18/48 对，中位耗时增加 6.50%，P90 增加 1.51%。保留原布局。见[实验与复现](../docs/hybrid-recovery.md)、[恢复与耗时图](../evidence/hybrid-recovery/recovery.png)和[先后次序对比](../evidence/hybrid-recovery/order.csv)。

**慢轮与线程位置**　固定八步内核和 8 个逻辑 CPU，分别轮换 MPI 进程和 OpenMP 主线程。短时高行成本更常在原 CPU 延续，但大多数下一轮已消失。仅平移一对 CPU 的候选在独立启动时中位耗时增加 18.21%，保留原布局。见[实验与复现](../docs/hybrid-position.md)、[逐轮换位图](../evidence/hybrid-position/traces.png)和[性能对照](../evidence/hybrid-position/position.png)。

**八步分块下的连续慢轮**　front 布局存在连续 12 轮超过 100 ms 的作业。前 8 步就能看到两个主线程的单位行耗时接近翻倍。新增 `--schedule adaptive-block8 --adjust-at 8,16` 比较调整时点，另可用 `--schedule adaptive-block8 --relax-cap` 单独研究移交上限。提前调整未稳定改善中位耗时和 P90，保留默认时点 8、24。见[诊断与复现](../docs/hybrid-front.md)、[对照图](../evidence/hybrid-front/front.png)和[逐批剔除结果](../evidence/hybrid-front/effects.csv)。

**单次与周期性负载调整**　新增 `--schedule adaptive-once` 和 `--schedule adaptive-block8`。在 2048²、96 步、4×2 算例中，八步分块在第 8、24 步重估分行。相对周期性 `adaptive`，三种绑核布局独立编译测试的中位数下降 7.89%～12.16%，P90 下降 0.91%～12.59%。同进程交错复测中 front 布局的 P90 上升 12.00%。默认仍用 `baseline`。见[实验设计与复现](../docs/hybrid-cadence.md)、[分位图](../evidence/hybrid-cadence/cadence.png)和[交错对照](../evidence/hybrid-cadence/paired.csv)。

**快慢轮与线程分工**　`--schedule adaptive` 现用 V3.4。大工作集短算例中，满足条件的双线程进程按四步块的实际耗时重新分行。2048²、96 步、4×2 对 V3.3 独立编译复核，三种布局的 P90 下降 8.63%～21.76%，中位耗时增加 1.48%～7.15%。默认保留 `baseline`。见[逐轮诊断与复现](../docs/hybrid-rounds.md)、[硬件计数、非自愿切换及 MPI 晚到图](../evidence/hybrid-rounds/diagnosis.png)和[验证日志](../evidence/hybrid-rounds/validation.log)。

**缓存复用和慢轮耗时**　`--schedule adaptive-v3.3` 启用 V3.3。大工作集短算例满足安全行数时，连续推进四步，主线程提前完成进程边界交换。2048²、96 步、4×2 的独立编译对照中，三种绑核布局的 P90 比 V3.2 下降 9.05%～13.95%，相对 MAD 均上升。默认仍为 `baseline`。见[算法与复测](../docs/hybrid-tail.md)、[轮次分布和等待](../evidence/hybrid-tail/tail.png)与[单线程缓存计数](../docs/pair-reuse.md)。

**大工作集的短算例**　`--schedule adaptive-v3.2` 启用 V3.2。每线程估算的双层分块超过 4 MiB 且满足混合布局和 64～191 步条件时，先用 4 步估计分行，再做两步分块。2048²、96 步、4×2 相对 V3.1 的主实验与追加复测分别节时 20.25% 和 18.03%（同轮节时率中位数）。10 批中位耗时均降低，80 轮中快 71 次。主实验相对 MAD 有所上升。见[测试设计与复现](../docs/hybrid-stability.md)、[逐轮图](../evidence/hybrid-stability/wave.png)及[复测数据](../evidence/hybrid-stability/confirm-effects.csv)。

**短算例与自适应分行**　默认保持 `baseline`。用 `--schedule adaptive-v3.1` 启用 V3.1。它根据双缓冲工作集和步数直接用固定 `combined`、仅用 4 步估计本地负载，或执行完整试跑。4×2、48 步下，640² 和 2048² 对 V2 的同轮节时率中位数为 8.60% 和 7.09%。大工作集专项里 V3.1 快于 V2 107/192 次，2048²、96 步胜负各半。见[预算规则与复测](../docs/hybrid-budget.md)、[大网格结果](../evidence/hybrid-budget/local.csv)、[V2 对照](../docs/hybrid-selection.md)与[V1 原理](../docs/hybrid-adaptive.md)。

```bash
mpirun --bind-to none -n 4 build-par/heat2d_hybrid --threads 2 --schedule adaptive verify
# 旧策略可将 adaptive 分别替换为 adaptive-v3.3、adaptive-v3.2、adaptive-v3.1、adaptive-v3、adaptive-v2、adaptive-v1
python3 -B scripts/init_report.py evidence/hybrid-init build-par/init-replay
python3 -B scripts/init_confirm.py evidence/hybrid-init/confirm build-par/init-replay/confirm
python3 -B scripts/batch_report.py evidence/hybrid-batch build-par/batch-replay
python3 -B scripts/warmup_report.py evidence/hybrid-warmup build-par/warmup-replay
python3 -B scripts/isolation_report.py evidence/hybrid-isolation build-par/isolation-replay
python3 -B scripts/recovery_report.py evidence/hybrid-recovery build-par/recovery-replay
python3 -B scripts/position_report.py evidence/hybrid-position build-par/position-replay
python3 -B scripts/front_report.py evidence/hybrid-front build-par/front-replay
python3 -B scripts/cadence_report.py evidence/hybrid-cadence build-par/cadence-replay
python3 -B scripts/round_report.py evidence/hybrid-rounds build-par/round-replay
python3 -B scripts/tail_snapshot.py evidence/hybrid-rounds/ab-spread
python3 -B scripts/tail_report.py evidence/hybrid-tail build-par/tail-replay
python3 -B scripts/tail_snapshot.py evidence/hybrid-tail/snapshot
python3 -B scripts/pair_reuse.py report evidence/hybrid-tail/reuse
python3 -B scripts/jitter_report.py evidence/hybrid-stability/screen build-par/stability-replay
python3 -B scripts/wave_report.py evidence/hybrid-stability build-par/stability-replay
python3 -B scripts/wave_report.py evidence/hybrid-stability build-par/stability-replay --confirm
python3 -B scripts/budget_report.py evidence/hybrid-budget build-par/budget-replay
python3 -B scripts/budget_confirm.py report evidence/hybrid-budget/confirm build-par/budget-replay/confirmation.csv
python3 -B scripts/budget_local.py report evidence/hybrid-budget/local build-par/budget-replay/local.csv
```

### 从干净目录重建程序和图表

让 `python3` 指向已装 NumPy 和 Matplotlib 的环境，也可以设置 `PYTHON` 为解释器路径。脚本每次创建独立的 `build-replay.*` 目录。本机检测到 Python 3.9+ 时，串行配置有 85 项测试，同时启用 OpenMP 与 MPI 后有 359 项。[混合推进验证](../evidence/nonuniform-hybrid/validation.log)和[三后端回归](../evidence/nonuniform-scale/validation.log)记录默认配置及开关对照。[串行加密实验](../evidence/nonuniform/validation.log)与[并行验证记录](../evidence/nonuniform-parallel/validation.log)列出实测结果。首版存档中 OpenMP + MPI [通过 26 项](../evidence/v1/ctest-OFF.log)，再启用 SIMD [通过 57 项](../evidence/v1/ctest-ON.log)。

```bash
bash scripts/reproduce.sh
# 可选。完整 SIMD 实验需要 Linux x86-64、G++、AVX2、binutils 和至少两个可绑定 CPU。
SIMD=ON bash scripts/reproduce.sh
```

[脚本](../scripts/reproduce.sh) 重新编译、运行 CTest 和算例、生成收敛图及封面，再从归档计时原始记录复算 11 张表，重画强扩展、MPI 分区和通信重叠图。要测本机速度，请按[统一计时方法](../docs/unified.md)单独采集，完整协议使用 16 个可见核心，每核两个逻辑 CPU。小机器可运行上面的算例并离线复算。

## 实测发现

在 Ryzen 9 8945HX、WSL2 Ubuntu 24.04 上固定 CPU，G++ 13.3 Release，Open MPI 4.1.6。各组预热 1 次、轮换次序实测 5 次，只计推进和必要通信。表中为中位毫秒数。MPI 每次取最慢进程。加速比使用同批分块 SIMD 串行核为基准，按行比较。

| 内部网格 | 步数 | 串行 | OpenMP · 16 线程 | MPI · 16 进程 |
|---|---:|---:|---:|---:|
| 1024² | 192 | 194.73 | 26.73（7.29×） | 30.96（6.29×） |
| 2048² | 48 | 183.68 | 48.46（3.79×） | 48.79（3.76×） |
| 3072² | 24 | 200.43 | 107.43（1.87×） | 92.27（2.17×） |

[五次范围与效率](../evidence/unified/summary.csv) · [串行和 OpenMP 原始记录](../evidence/unified/local.csv) · [MPI 逐进程记录](../evidence/unified/ranks.csv)

![三个工作集的强扩展曲线及最慢进程的分段计时](../evidence/unified/unified.png)

**把等待移到内部行计算之后，收益有多大？** 另测 1024²、16 进程、384 步，固定同样的非阻塞请求和行遍历顺序，耗时从 52.56 缩短到 48.41 ms，降低约 7.9%。在 2048²、16 进程、96 步的五批复测中，对照与重叠的耗时比为 0.969～1.090。保留阻塞 `Sendrecv` 为默认，按需选择 `--exchange overlap`。[四种通信顺序及对照证据](../docs/overlap.md)

## 源码入口与适用范围

| 问题 | 实现 | 验证与说明 |
|---|---|---|
| 如何存储两层温度、保证显式更新稳定 | [Field](../include/heat2d/field.hpp) · [五点模板](../include/heat2d/solver.hpp) · [时间推进](../src/solver.cpp) | [离散模态检查](../src/verify.hpp) · [独立公式](../tests/cli.py) |
| 加密后如何分配热容量、限制时间步 | [坐标轴](../include/heat2d/nonuniform.hpp) · [守恒更新](../src/nonuniform.cpp) | [热量独立核算](../tests/nonuniform_balance.cpp) · [局部加密实验](../scripts/nonuniform_study.py) |
| 怎样减少数据搬运和线程同步 | [时间分块](../src/sweep.hpp) · [OpenMP](../src/openmp.cpp) | [缓存对照](../docs/cache.md) · [OpenMP 扩展](../docs/omp-scale.md) |
| 如何核验 SIMD 和性能上限 | [向量化内核](../src/simd/) · [反汇编检查](../scripts/check_symbols.py) | [工作集](../docs/simd.md) · [Roofline](../docs/roofline.md) · [排错记录](../evidence/v1/symbols.txt) |
| MPI 分区边缘如何更新 | [分区](../src/mpi_domain.hpp) · [通信调度](../src/mpi_overlap.hpp) | [分区图](../evidence/overlap/partition.svg) · [两个时间层测试](../tests/mpi_fields.cpp) |

原有求解入口使用单位正方形、常扩散系数 α = 1、零 Dirichlet 边界、无热源和均匀网格。独立串行 Neumann 接口支持矩形均匀网格和四边恒定外法向梯度。以上两类边界的显式格式要求 rₓ + rᵧ ≤ 1/2。串行 [Robin](../docs/robin.md) 和[串行及并行混合边界](../docs/mixed-parallel.md)接口按对流换热系数和网格间距进一步限制步长。实测来自单机共享内存环境，跨节点通信、真实材料参数和实验数据校准均未验证。项目开发使用了 AI 辅助，代码、命令、数值基准和原始计时均可在本地检查。
