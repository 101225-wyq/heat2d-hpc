# 多材料显式 MPI 的物理边界与系数复用

**H131～H132 · 2026-12-29 · `99b9efa`**　固定 [H130 的紧凑内点](material-reduce.md)，保留每步温度交换与全局溢出检查。四进程求解 48 步时，能连续推进就先用一次调用。需要分段输出或检查时，同一分区上复用固定系数最有价值。分四次各推进 12 步，`wall-reuse` 相对分四次重新装配的 `compact` 加速 **2.27～2.49 倍**。此比值只适用于相同分段方式。默认策略仍是 `base`。

[正式样本](../evidence/material-wall/samples.csv) · [逐进程逐调用记录](../evidence/material-wall/calls.csv.gz) · [统计表](../evidence/material-wall/summary.csv) · [验证日志](../evidence/material-wall/validation.log)

![单次推进、分段推进与装配成本](../evidence/material-wall/performance.png)

## 一次连续推进，端行快多少

单位为 ms，耗时列给出中位数 / P90。端行列单位为 μs，表示诊断轮中单条物理端行处理 48 次的累计时间，取 rank 0、3 均值后跨轮取中位数。CPU 差为计算阶段首末进程平均线程 CPU 时间相对中间两进程均值的差，正数表示首末进程耗时更多。箭头方向为 `compact` → `wall`。

| 网格与材料界面 | 原端行，整次 | 新端行，整次 | 端行 μs | CPU 差 | 新版较快轮数 |
|---|---:|---:|---:|---:|---:|
| 64² 对齐 | 1.077 / 1.591 | 0.926 / 1.119 | 47.28 → 12.71 | +27.1% → +1.8% | 9/12 |
| 64² 穿过 | 1.208 / 2.012 | 0.946 / 1.192 | 44.85 → 11.13 | +5.4% → +0.9% | 9/12 |
| 256² 对齐 | 14.242 / 16.657 | 10.034 / 15.434 | 210.76 → 45.55 | +5.6% → −2.4% | 8/12 |
| 256² 穿过 | 12.254 / 15.261 | 11.784 / 13.443 | 172.09 → 45.05 | +4.1% → +0.4% | 8/12 |
| 1024² 对齐 | 198.707 / 246.794 | 206.103 / 230.818 | 987.77 → 217.96 | −0.3% → −7.4% | 7/12 |
| 1024² 穿过 | 205.586 / 233.404 | 208.375 / 243.686 | 928.75 → 240.60 | −2.3% → +2.0% | 5/12 |

- 两条端行的更新各快 3.72～4.63 倍。64² 对齐时首末进程的计算 CPU 时间差明显缩小，四进程平均归约用时从 0.253 降至 0.180 ms。小网格更值得试 `wall`。
- 1024² 时每个进程有 256 行，首末各自只改变一行。对齐算例的单条端行累计节约约 0.77 ms，整次耗时约 200 ms，且两端并行执行。首末进程原先已无明显 CPU 负担。两种布局的整次中位数分别增加 3.72%、1.36%，P90 一降一升。对齐组虽有 7 轮更快，两个总体中位数的排序却相反，不能由少数轮次推断稳定退步或收益。
- 分项记录来自不同于正式计时的诊断轮，包含计时器本身。装配、内点计算与同步的轮间差异可超过端行节省量。不能用端行耗时差直接解释整次变化，也无法据此判定宿主机调度或内存带宽是原因。[各 rank 分项](../evidence/material-wall/workers.csv)保留了反例。

## 四次推进，分离端行与装配复用

每列均为 **4 × 12 步**，只分发和收集一次温度场。`compact` 和 `wall` 每次调用都分发物性并装配，`reuse` 和 `wall-reuse` 首次装配，后续命中三次。单位 ms，中位数 / P90。加速比为第一种与第四种的中位数之比。

| 网格与材料界面 | compact | wall | reuse | wall-reuse | 加速比 |
|---|---:|---:|---:|---:|---:|
| 64² 对齐 | 2.261 / 2.824 | 2.411 / 2.874 | 1.052 / 1.628 | 0.977 / 1.199 | 2.32× |
| 64² 穿过 | 2.242 / 3.365 | 2.355 / 3.177 | 1.056 / 1.209 | 0.986 / 1.216 | 2.27× |
| 256² 对齐 | 26.905 / 39.087 | 30.727 / 36.819 | 12.259 / 18.035 | 10.814 / 14.339 | 2.49× |
| 256² 穿过 | 26.629 / 37.529 | 30.615 / 38.006 | 13.371 / 19.198 | 10.817 / 14.072 | 2.46× |
| 1024² 对齐 | 528.920 / 600.910 | 562.774 / 639.491 | 243.884 / 256.079 | 215.994 / 244.105 | 2.45× |
| 1024² 穿过 | 509.174 / 608.353 | 521.625 / 630.326 | 212.876 / 260.116 | 216.152 / 265.328 | 2.36× |

单独换端行，六组的整次中位数都增加了 2.4%～15.0%。例如 256² 对齐时，诊断轮平均每个进程首次装配阶段从 5.21 增至 6.26 ms，后续每次从 5.54 增至 6.33 ms，端行累计仅省约 0.10 ms。装配变化也包含系统波动，尚不能认定来自特定分配操作。

**复用贡献占主导**。单独复用使中位数降低 49.8%～58.2%，快 71/72 轮。两项合用相对分段基线快 72/72 轮，P90 六组都降。相对单独复用仅快 45/72 轮，1024² 穿过时只有 5/12 轮更快，中位数与 P90 都略高。相对一次 `wall` 只快 29/72 轮。建议需要分段的 1024² 穿过算例先试 `reuse`，无需分段时直接比较一次 `compact` 与 `wall`。

| wall-reuse | 首次调用 → 后续每次，ms | 首次装配阶段 → 命中阶段，ms |
|---|---:|---:|
| 64² 对齐 | 0.553 → 0.102 | 0.469 → 0.006 |
| 64² 穿过 | 0.530 → 0.101 | 0.375 → 0.007 |
| 256² 对齐 | 7.231 → 1.095 | 6.281 → 0.096 |
| 256² 穿过 | 7.236 → 0.966 | 6.397 → 0.103 |
| 1024² 对齐 | 134.820 → 21.894 | 107.390 → 2.112 |
| 1024² 穿过 | 144.437 → 23.747 | 103.845 → 2.236 |

调用耗时取正式轮每次 `advance_material` 的四进程最大值，再对后三次取均值，最后跨轮取中位数。装配阶段取诊断轮进程均值，含快照比对、命中广播和边界投影，参数一致性检查单列为 `agree`。最慢进程可以随调用变化，不能把各列相加还原总时间。两种复用策略的诊断轮共核对 1,728 个进程级命中，预热未带入正式轮。

## 计算方法与实现

### H131 只修改全局物理端行

[行装配与更新](../src/material.cpp)以全局行号区分物理边界和进程切口。切口两侧照常用两个半间距热阻串联求面热导，读旧层邻居。只有全局首行和末行分别使用 `+cols` 与 `−cols` 的朝内步幅。即便某个进程只有一行，所需内邻居也可以来自相邻进程。角点沿用完整标量规则，冲突的两条定温边在装配时拒绝。

- Dirichlet 端行的非角点直接填定温值。Neumann 与 Robin 的非角点分别用 `compact_wall<false>` 和 `compact_wall<true>`。五个连续数组存放左右面系数、朝内面系数、体源增量和外表面项。相同端行共享边界类型，逐点保留随物性变化的系数。
- 令控制体法向宽度为 $w_y$，体积热容为 $C$。三个面增量均为 $a_f(T_f^n-T^n)$，$a_f=\Delta t\,k_f/(C w_f d_f)$，其中 $w_f$ 是对应方向的控制体宽度，$d_f$ 是节点间距。体源 $\Delta t\,Q/C$ 只加一次。指定外法向温度梯度 $g$ 时加 $\Delta t\, k g/(C w_y)$，对流时加 $b(T_\infty-T^n)$，$b=\Delta t\,h/(C w_y)$。零换热系数跳过温差，避免极端温度下的零乘无穷。
- 自由节点继续检查 $\sum_f a_f+b\le 1$，包含解析上界和舍入后的系数检查。保留原浮点加法分组，非有限中间结果回退到较宽精度重新计算。GCC 13.3 对内点和两条端行循环都报告 16 字节向量，未启用 fast-math。端行提速同时包含布局和分支的影响。

### H132 固定系数跨调用复用

[分区对象](../include/heat2d/mixed_mpi.hpp)用 `unique_ptr` 持有[一份分布式装配结果](../src/material_cache.hpp)。[推进流程](../src/material_mpi.cpp)由全体进程共同执行。网格、步长、边界与模式仍须跨进程一致。仅 `reuse` 和 `wall_reuse` 查询或替换缓存，其他模式绕过已有缓存。

1. rank 0 比较两轴所有节点、步长、四边类型和参数、端行策略与每个节点的 $k,C,Q$。比对物性数组前静态检查布局，逐字段比对边界，保留正负零区别。换地址且值相同可以命中，原地修改一个节点会重新装配。温度场和本次步数不影响系数。
2. 广播命中结果。未命中时在临时存储中分发物性、交换切口导热系数、检查稳定性并装配。全体成功后才替换旧结果，失败保留原缓存和场。命中时跳过上述物性操作。两条路径都重新投影定温值，包括零步调用和重新分发初温之后。
3. 逐步交换旧层温度，归约溢出标志，通过后才换层。出现溢出时当前层停在最后接受步，临时层内容不承诺可用。有效系数可继续用于新温度场。

系数在分区销毁或替换前常驻。1024² 时根进程仅物性快照就增加 24 MiB，另有坐标与各进程的系数。替换时新旧两份装配结果可同时占用内存。每次命中仍需比较两个 24 MiB 数组，工作量随节点数增长。下一项可比较显式不可变算子与全量比对的时间、内存和误用风险。

在已初始化 MPI 并创建 `slab` 的程序中，可按[基准的调用方式](../tools/material_wall_bench.hpp)复用。执行多次独立 CLI 不会保留这个对象。

```cpp
// 所有进程执行同一流程。initial、result、map 的内容由 rank 0 提供。
slab.scatter(rank ? nullptr : &initial);
for (int part = 0; part < 4; ++part) {
    slab.advance_material(12, dt, grid, rank ? nullptr : &map, bc, nullptr,
                          heat2d::distributed::MaterialPolicy::wall_reuse);
}
slab.gather(rank ? nullptr : &result);
```

## 实验设计与正确性

**输入**　[算例生成器](../tools/material_bench.cpp)在单位方形上构造两个方向拉伸参数为 0.6、−0.4 的非均匀网格，表内规模为节点数。材料 $(k,C,Q)$ 分别为 $(1,2,12)$ 与 $(8,3,-5)$。水平界面与中间进程切口重合为对齐，竖直界面穿过所有切口为穿过。初温 $20+30x(1-y)$，左、右、下、上为 `D:25 R:3:15 N:0.25 R:2:10`。步长取该输入串行稳定上限的 0.8 倍。同一网格和布局的六种方案完成相同的物理时间，不跨网格比较精度或模拟终止时刻。

**计时**　[环境](../evidence/material-wall/environment.txt)为单机 WSL2、Ryzen 9 8945HX、Open MPI 4.1.6、GCC 13.3，Release `-O3 -DNDEBUG -ffp-contract=off`，四进程各一线程。CPU 8、10、12、14 分属不同物理核。[运行脚本](../scripts/material_wall_run.py)用两个 Williams 方阵平衡六种方案的顺序及相邻关系。共 12 轮、72 次独立 MPI 计时作业，每个作业覆盖六种输入。轮内各策略绑核一致，每个 rank 在每个核上各运行三轮。启动前检查 0.4 s 的来宾 CPU 负载，均值上限 5%、单核上限 25%，[实测](../evidence/material-wall/load.csv)均一次通过，最大均值 2.5%、最大单核 5%。

每案热身 4 步、正式 48 步、诊断 48 步，各用新分区。屏障后从温度分发计到收集和分区释放，取各进程 `MPI_Wtime` 本地总时间最大值。包括装配、命中检查、推进、通信和缓存释放，排除进程启动、输入生成、稳定上限查询、分区创建、结果核对和记录汇总。分段实验未写中间文件。正式轮仅计总时间与各次调用时间。诊断轮另用单调时钟量端行、`CLOCK_THREAD_CPUTIME_ID` 量计算线程 CPU 时间，两者均已包含在计算阶段内。固定先正式后诊断，不能直接用二者相减估算纯采样开销。[统计脚本](../scripts/material_wall_report.py)用 12 个样本中排序第 11 个作 P90。样本有限，结果仅代表这次单机运行。

**独立验证**

- [行级差分](../tests/material_wall_rows.cpp)覆盖 125,000 个行案例，含 50,000 个端行，检查稳定上限、投影、更新字节和成功标志一致。19,600 个行案例按预期返回溢出。
- [串并行测试](../tests/material_parallel.cpp)用四种策略、1～5 进程、每组 1,426 次常规双层对照，总计 28,520 次，包含 81 种边界组合。另有 345 次装配专项对照，覆盖原地修改、独立副本、策略切换、无效替换、重新分发、溢出与重启。六种性能输入各比较连续 48 步和逐步调用，四策共 1,176 次双层对照。常规、规模及 432 次正式和 432 次诊断中的当前层和前一层最大绝对差均为 0，门限 $10^{-12}$。
- [热量核算](../tests/material_parallel_heat.hpp)从物理坐标独立重算半间距热阻、旧层面热流与两层储热差，计入体源、外边界和定温反力。要求材料界面及分区切口两侧交换量相消。[小网格](../evidence/material-wall/balance.csv) 120 × 100 步和[性能规模](../evidence/material-wall/scale.csv) 24 × 48 步，共 13,152 步。区域、分区、全域单步最大绝对残差分别低于 $1.96×10^{-15}$、$1.93×10^{-15}$、$5.99×10^{-15}$，累计低于 $1.03×10^{-13}$。单步与累计门限分别为 $10^{-12}$ 和 $10^{-11}$。
- [解析解核验](../evidence/material-wall/interface.csv)含界面在切口、偏一行、穿过切口三种布局。稳态导热率比 1:1000 及反向，瞬态四级加密。四策共 72 组串行、4 线程 OpenMP 与 4 进程 MPI 的 CSV 逐字节一致，最细两级温度最大误差收敛阶 1.971～1.988，通量阶 1.978～2.001。三类表都与 H127～H128 存档逐项匹配。
- [回放测试](../tests/material_wall_records.py)要求拒绝 14 种错误记录，包括首段误命中、内部进程出现端行、前一层超差和错误热量数据。工程验证不代表个人已掌握。

## 复现

在项目根目录使用 Ubuntu、GCC、Ninja、CMake、Python 3、Open MPI 和 OpenMP。先编译并执行材料测试。干净导出复建 49/49 通过，基准可执行文件 SHA256 与采样版一致。另在 ASan + UBSan 下通过 49/49，关闭了泄漏检测。全量并发回归首轮 337/338，既有 `hybrid_reference` 超过 240 s。保持原时限单独复测，147.07 s 通过。详见[验证日志](../evidence/material-wall/validation.log)。

```bash
set -eo pipefail
b=build-matwall
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_MPI=ON -DHEAT2D_OPENMP=ON \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j6
ctest --test-dir "$b" -j6 -R '^material_' --no-tests=error --output-on-failure
```

**快速核对**　用三进程、100 步比较两层材料算例。四次 `cmp` 成功时无输出。后两条 Python 命令只需要标准库。

```bash
set -eo pipefail
b=build-matwall
a=(solve examples/two_layer.csv 100 0.002 D:100 D:20 N:0 N:0)
"$b/heat2d_material" "${a[@]}" >"$b/reference.csv"
for policy in compact wall reuse wall-reuse; do
  mpiexec -n 3 "$b/heat2d_material_mpi" "${a[@]}" "$policy" >"$b/$policy.csv"
  cmp "$b/reference.csv" "$b/$policy.csv"
done
python3 -B scripts/material_wall_report.py
python3 -B tests/material_wall_records.py
"$b/material_wall_rows"
```

**重算解析解、场和热量**　包括 MPI 1～5 进程、OpenMP 和串行对照。保留结果，避免与性能计时同时运行。跨工具链时数值可能满足物理门限但达不到相同工具链的逐字节要求。

```bash
set -eo pipefail
b=build-matwall
python3 -B scripts/material_wall_verify.py --build "$b" --out "$b/checks" --jobs 2
for name in balance scale interface; do
  cmp "$b/checks/$name.csv" "evidence/material-wall/$name.csv"
done
```

**重新计时**　等主机空闲，按 `lscpu -e=CPU,CORE,SOCKET` 和 `taskset -pc $$` 选择四个不同的物理核。下例为本机绑定。绘图使用 Matplotlib、NumPy 和中文字体。仅复画原始数据时，将最后一行参数改为 `--data evidence/material-wall --out build-matwall/performance.png`。

```bash
set -eo pipefail
b=build-matwall
out="$b/run-$(date +%Y%m%d-%H%M%S)"
python3 -B scripts/material_wall_run.py --build "$b" --out "$out" --cpus 8 10 12 14
cp "$b"/checks/{balance,interface,scale}.csv "$out/"
python3 -B scripts/material_wall_report.py --data "$out" --write
python3 -B scripts/material_wall_report.py --data "$out"
~/.venvs/science/bin/python -B -W error scripts/material_wall_plot.py --data "$out" --out "$out/performance.png"
```
