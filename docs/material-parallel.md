# 多材料热传导的 OpenMP 与 MPI 并行验证

**H127～H128 · 2026-12-29 · `5ab8a49`**　同一份[材料 CSV](../examples/two_layer.csv)可在串行、OpenMP、MPI 三种显式 Euler 实现间切换。静态物性可以随节点变化。实测单机四核，OpenMP 相对串行加速 3.05～3.57 倍，MPI 加速 2.39～3.17 倍。三种实现的两层场在本机对照中最大绝对差为 0。隐式 PCG 仍由[串行入口](implicit.md)提供。

[快速复现](#复现) · [原始计时](../evidence/material-parallel/samples.csv) · [统计汇总](../evidence/material-parallel/summary.csv) · [测试日志](../evidence/material-parallel/validation.log)

![两种材料布局、三种网格规模的中位耗时、P90 与加速比](../evidence/material-parallel/performance.png)

后续[四种 MPI 策略对照](material-reduce.md)使用同一物理输入，分解四个进程的归约到达偏差和行交换等待。以下记录保留 H127～H128 当时的默认策略与测试规模。

## 界面与分区切口

设 $P,N$ 为相邻节点，间距 $d$，公共面的面积为 $A$，取单位厚度。物理模型继承[串行材料场](material.md)，界面位于中点，理想接触。两段热阻串联，正方向取从 $P$ 流向 $N$。

$$
G_{PN}=\frac{A}{d/(2k_P)+d/(2k_N)},\qquad
F_{P\to N}=G_{PN}(T_P^n-T_N^n).
$$

左右两个控制体共享同一个 $G$，两个外向热流互为相反数。不同的体积热容 $C$ 和体积 $V$ 会使温度增量不同。举例，$A=d=1$、$k_P=1$、$k_N=1000$ 时，面热导约 1.998。若直接平均两侧导热系数，会得到 500.5。仅检查串并行是否一致，无法发现所有实现共同犯下的这个错误。

[行系数](../src/material.cpp)以全局坐标和全局行号装配，统一应用 $C_P V_P$、体热源 $Q_P V_P$ 及真实外边界。自由节点取下列显式单调性充分条件，并检查舍入后的损失系数之和不超过 1。定温节点直接投影，角点若有两个定温值则要求相等。

$$
\Delta t\le\min_{P\ \mathrm{free}}
 \frac{C_P V_P}{\sum_N G_{PN}+\sum_{f\in R(P)} h_f A_f}.
$$

| 切口相对物理界面的位置 | 传给邻进程的内容 | 最容易遗漏的检查 |
|---|---|---|
| 水平面正好重合 | 相邻两行的 $k$ 在装配前互换，每步交换旧温度 | 两侧用各自的 $C V$，面热导必须相等 |
| 相差一行 | 切口两侧同材，跳变在进程内部 | 只按真实节点取 $k$，切口位置变化不能移动物理界面 |
| 竖直面穿过切口 | 同一条行消息内有多种 $k$ | 保持列顺序，逐列计算法向通量 |
| 阶梯、包围区、棋盘格 | 按整行交换，允许一个进程只有一行 | 同一行可能同时发给两个邻居，两处接收缓冲区必须分开 |

### 源码入口

1. [MaterialRow](../src/material_step.hpp) 和 [prepare / project / update](../src/material.cpp) 供三种实现共用。每次推进先验证物性和步长，再写定温点。更新只读旧层，体源只加一次。`material_dt_limit` 使用相同装配路径，查询上限时不保存每个节点的系数。
2. [advance_material_omp](../src/material_omp.cpp) 在一个线程组中按静态行划分完成装配、投影和推进。每步在写完新层后同步一次，各线程交换自己的指针，最后按成功步数的奇偶性提交。装配异常在并行区内捕获。溢出标记保存失败步号，避免进度较快的线程让其他线程提前一轮退出。
3. [MixedSlab::advance_material](../src/material_mpi.cpp) 复用[行分区](../src/mixed_mpi.cpp)，最多每个物理行一个进程。只有 rank 0 提供全量物性表，轴坐标在各进程复制。`MPI_Scatterv` 以一个节点的 3 个 double 为单位分发 $k,C,Q$。`MPI_Type_vector(cols,1,3,MPI_DOUBLE)` 从首个 $k$ 起，每隔 3 个 double 取一项。只在每次推进调用的装配阶段交换这两条边缘导热系数行，随后释放局部物性副本。静态物性续算若分多次调用，每次都会重新分发并装配。
4. [温度交换](../src/mpi_domain.hpp)使用两次 `MPI_Sendrecv`。每步只交换旧温度行，外部邻居为空时用原有物理边界。各进程只写所属节点，幽灵行不计热量。各自检查局部上限且全体通过，等价于满足全局最小上限。每步用 `MPI_Allreduce` 汇总溢出标志，通过后才换层。失败时当前层保留最后接受的解，临时层可能已部分写入。

[并行 CLI](../src/material_cli.cpp) 均支持 `limit` 与 `solve`。MPI 只由根进程读写 CSV，`limit` 在根进程查询。`solve` 按分区执行，续算时可选择不同进程数。[Open MPI 4.1.6 的向量类型实现](https://github.com/open-mpi/ompi/blob/v4.1.6/ompi/datatype/ompi_datatype_create_vector.c#L32-L57)可用来核对 stride 与旧类型跨度的关系。

## 正确性证据

### 独立解析解

[脚本](../scripts/material_interface.py)在 4 线程、4 进程和串行上使用同一份输入，要求 18 组最终 CSV 逐字节一致。解析解单独检查温度及通量。三种布局分别是界面与切口重合、错开一行、垂直穿过三个切口。详见[原始误差](../evidence/material-parallel/interface.csv)。

- **稳态**　每种布局把 1 与 1000 的导热系数正反放置。法向温度分段线性，叠加切向温度梯度 3，确保竖直界面情形也有热量穿过水平切口。最大温度误差 $1.43\times10^{-14}$ 以内，切口热流最大相对误差 $8.29\times10^{-13}$ 以内，界面两侧相邻面相对通量差小于 $2.33\times10^{-12}$。
- **瞬态**　法向区间数 15、31、63、127，切向 7。界面固定在 $1/2$，错开布局通过调整节点坐标实现。沿法向定义 $r=\int_0^x 1/k(s)\,ds$，$L=r(1)$，$k=1,4$，$C=4/k$，$Q=32/k$。采用[双层平板解析解](../scripts/material_study.py)，终点 $t=1/64$。步数向上取整使 $\Delta t\le0.8\Delta t_{\max}$，再等分到终点。热流取解析温度对热阻坐标导数的负值。瞬态相邻面之间允许储热和热源贡献。
- **收敛标准**　用真实区间数比计算观测阶。最后两次加密的最大温度误差、加权 $L_2$ 和界面热流相对误差阶都须在 1.85～2.15，最细网格最大温度误差小于 0.001、界面热流相对误差小于 $5\times10^{-5}$。这里同时缩小空间步长和时间步长，不能据此推断显式 Euler 的时间精度为二阶。

| 布局 | 最细网格最大温度误差 | 界面热流相对误差 | 末次最大温度误差阶 | 末次 $L_2$ 阶 | 末次热流阶 |
|---|---:|---:|---:|---:|---:|
| 重合 | 6.419×10⁻⁴ | 3.317×10⁻⁵ | 1.988 | 2.000 | 2.001 |
| 错开一行 | 6.328×10⁻⁴ | 3.255×10⁻⁵ | 1.971 | 1.990 | 1.978 |
| 垂直穿过 | 6.419×10⁻⁴ | 3.317×10⁻⁵ | 1.988 | 2.000 | 2.001 |

### 两层场与独立热量收支

[回归程序](../tests/material_parallel.cpp)覆盖 OpenMP 1、2、4、8 线程和 MPI 1～5 进程，每个配置 1,426 次两层场对照，共 12,834 次。包括 2 组网格 × 81 种 D/N/R 组合 × 5 段推进（0、1、2、7、16 步），时间步取稳定上限。还检查 100 步连续推进与 13+36+51 步续算、单行分区、切换物性及故障恢复。越过上限一个浮点间隔、非法物性、进程间坐标不一致或单个进程溢出必须全体拒绝。[CLI 测试](../tests/material_parallel_cli.py)还验证 11+26 步文件续算等价于连续 37 步。

[热量核算器](../tests/material_parallel_heat.hpp)从坐标差重建控制体和两侧半间距热阻，用 `long double` 从旧温度层求通量，不调用求解器的面系数或边界计算。对材料区域或分区 $S$，每步核算

$$
R_S=\sum_{P\in S} C_P V_P (T_P^{n+1}-T_P^n)
 + \Delta t\left(\sum_{f\in\partial S}F_f^n-\sum_{P\in S}Q_P V_P\right).
$$

通量以流出为正。Neumann 输入为外法向温度梯度 $g$，流出功率是 $-k g A$，Robin 为 $hA(T^n-T_\infty)$。定温节点由恒温器平衡体源、内部面与其他自然边界，初次投影后的温度作为能量初值。跨界面和跨切口的两个方向分别积分，检查相消。`abs_overlap` 累计界面与切口同时经过的面上单向绝对热量。重合时须有非零传热，垂直穿过时两者没有共用面。OpenMP 的分区项按虚拟行带核算，不代表运行时对线程分工的观测。

| 验证集合 | 步数 | 节点最大残差 | 材料区最大残差 | 行带最大残差 | 全域单步最大 | 全域累计最大 |
|---|---:|---:|---:|---:|---:|---:|
| [6 种小网格布局 × 9 配置](../evidence/material-parallel/balance.csv) | 5,400 | 3.28×10⁻¹⁶ | 1.38×10⁻¹⁵ | 1.93×10⁻¹⁵ | 1.93×10⁻¹⁵ | 7.96×10⁻¹⁵ |
| [3 种实测规模 × 2 布局 × 2 后端](../evidence/material-parallel/scale.csv) | 576 | 5.82×10⁻¹⁸ | 1.96×10⁻¹⁵ | 7.56×10⁻¹⁶ | 5.98×10⁻¹⁵ | 1.02×10⁻¹³ |

绝对残差以单位厚度算例的热量计。验收要求节点、材料区、行带、全域单步均小于 $10^{-12}$，累计小于 $10^{-11}$。小网格含绝热无源、正负体源、恒温器、混合角点与 5 行分给 5 个进程的棋盘格。实际规模另跑 `--scale`，每案检查 48 次逐步换层与 1 次整段 48 步的两层解，共 588 次附加对照。所有两层场差均为 0，允许最大绝对差 $10^{-12}$。这些逐步检查包括重复装配、分发、收集与热量核算，单独运行，不计入性能样本。

## 四核实测

[环境](../evidence/material-parallel/environment.txt)为单机 WSL2、Ryzen 9 8945HX、GCC 13.3、Open MPI 4.1.6，Release `-O3 -DNDEBUG -ffp-contract=off`。串行固定 CPU 8，OpenMP 4 线程 close/active 和 MPI 4 个单线程进程均绑定 8、10、12、14，分属来宾系统报告的四个不同核心。[启动前检查](../evidence/material-parallel/load.csv)在每次作业前观测 400 ms，平均忙碌率不超过 5%，任一核不超过 25%。36 次全部首次通过，最大均值 3.77%，最高单核 12.5%。未锁频，也没有控制宿主机和 SMT 兄弟线程。

[算例](../tools/material_bench.cpp)为单位正方形，`n` 为每轴节点数，两个方向的 `Axis::stretched` 参数依次为 0.6、−0.4。初温 $20+30x(1-y)$，左、右、下、上为 `D:25 R:3:15 N:0.25 R:2:10`。按行或列索引在 `n/2` 处分层，前半区域 $(k,C,Q)=(1,2,12)$，后半区域 $(8,3,-5)$。四等分行带时，水平界面与中间切口完全重合，竖直界面穿过三条切口。每个算例的三种实现使用相同的 $\Delta t=0.8\Delta t_{\max}$ 和 48 步。不同布局和规模的物理终点各异，适合比较固定计算量下的并行加速，不能比较到相同物理时刻的求解成本。

[运行器](../scripts/material_parallel_run.py)每个区组分开启动三种实现。两批各遍历 6 种启动顺序，第二批反向遍历，每轮切换算例顺序。各算例先热身 4 步，恢复初值后执行 48 步正式计时，再单独恢复初值做 48 步诊断。216 次正式计时和 216 次诊断均保留，逐次对照预先生成的串行两层场。计时包含验证物性、装配、边界投影、推进与系数释放，MPI 另含两层温度分发与收集、物性分发和切口交换。排除进程启动、文件读写、网格与初场构造、步长查询、分区对象构造和验算。MPI 取最慢进程的总时长，同一轮分项取自该进程。

以下为中位数 / P90，单位 ms。每格 12 次，P90 为从小到大第 11 个样本。加速比为同案串行中位数除以并行中位数。所有并行组都在 12 个配对区组中快于对应串行结果。

| 节点 | 界面 | 串行 | OpenMP | MPI | OpenMP 加速 | MPI 加速 |
|---|---|---:|---:|---:|---:|---:|
| 64² | 重合 | 3.397 / 4.018 | 1.087 / 1.653 | 1.423 / 1.688 | 3.13× | 2.39× |
| 64² | 穿过 | 3.397 / 4.379 | 0.979 / 1.592 | 1.288 / 1.802 | 3.47× | 2.64× |
| 256² | 重合 | 58.18 / 65.24 | 16.28 / 25.02 | 19.93 / 25.43 | 3.57× | 2.92× |
| 256² | 穿过 | 59.45 / 76.58 | 18.64 / 35.14 | 18.74 / 23.06 | 3.19× | 3.17× |
| 1024² | 重合 | 1128.13 / 1282.50 | 369.62 / 407.71 | 392.22 / 467.59 | 3.05× | 2.88× |
| 1024² | 穿过 | 1104.88 / 1178.86 | 346.84 / 415.55 | 405.00 / 517.60 | 3.19× | 2.73× |

### 通信和同步占用

[统计脚本](../scripts/material_parallel_report.py)仅用独立诊断样本分析分项。OpenMP 的计算与屏障等待按线程平均。MPI 的 `wait` 是入口参数一致性检查，`setup` 包含物性分发、导热系数交换、装配和定温投影。`coord_pct` 对 OpenMP 取各轮平均线程等待除以诊断时长的中位数，对 MPI 取温度分发、参数一致性、温度交换、失败归约和收集之和占诊断时长的中位数。它包括晚到进程带来的等待，未单列装配内部的通信。单独取中位数后的各阶段不能直接相加重建一次运行。

| 节点与界面 | OpenMP 屏障占比 | MPI 上述五项占比 | MPI 交换旧温度 ms | MPI 失败归约 ms | MPI 装配等 ms |
|---|---:|---:|---:|---:|---:|
| 64² 重合 | 11.5% | 29.1% | 0.09 | 0.17 | 0.36 |
| 64² 穿过 | 13.5% | 26.6% | 0.08 | 0.12 | 0.35 |
| 256² 重合 | 14.0% | 22.1% | 0.20 | 3.23 | 6.73 |
| 256² 穿过 | 11.1% | 17.4% | 0.17 | 2.18 | 6.20 |
| 1024² 重合 | 10.5% | 15.4% | 2.47 | 42.90 | 127.09 |
| 1024² 穿过 | 10.6% | 12.3% | 2.33 | 33.03 | 120.47 |

- 小网格 MPI 协调占比最高。1024² 重合布局的每步失败归约累计中位数是相邻温度行交换的约 17 倍。它包含等待慢进程到达的时间。要定位瓶颈还需记录每个进程的计算结束时刻与归约返回时刻，不能仅据此推断通信链路慢。
- 两种布局交换的元素数相同。1024² 的 MPI 重合 / 穿过中位数第一批约 415 / 366 ms，第二批约 388 / 440 ms，排序反转。当前数据不支持把重合界面判为固定的额外开销。256² 穿过布局的 OpenMP 与 MPI 各赢 6 轮，MPI 的 P90 较低。每组仅 12 次，长尾估计仍易波动。
- 后续优先验证固定物性与步长下跨调用复用装配结果，及归约前的进程到达偏差。复用要明确网格、物性、边界和步长变化时如何失效。仍需保留数值异常时所有进程共同停在最后有效层的语义。未验证多机扩展、MPI + OpenMP 联合推进、温度相关物性或非零接触热阻。

## 复现

在 Heat2D 根目录用 Bash 执行。依赖 CMake 3.22+、Ninja、C++17、OpenMP、Open MPI、Python 3.9+。下列构建使用 Linux，至少预留 5 个 MPI 槽位。仅运行材料场和统计核对无需绘图库。完整回归还需满足[全项目依赖](reproduce.md)。本次实测 Python 3.12.3，绘图环境 NumPy 2.5.5、Matplotlib 3.11.2，字体使用微软雅黑或 Noto Sans CJK SC。

```bash
set -eo pipefail
b=build-matpar
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON \
  -DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror -ffp-contract=off'
cmake --build "$b" -j8
ctest --test-dir "$b" -R '^material_' --no-tests=error --output-on-failure
a=(solve examples/two_layer.csv 100 0.002 D:100 D:20 N:0 N:0)
"$b"/heat2d_material "${a[@]}" >"$b/serial.csv"
OMP_NUM_THREADS=4 OMP_DYNAMIC=false "$b"/heat2d_material_omp "${a[@]}" >"$b/omp.csv"
mpiexec -n 3 "$b"/heat2d_material_mpi "${a[@]}" >"$b/mpi.csv" </dev/null
cmp "$b/serial.csv" "$b/omp.csv"
cmp "$b/serial.csv" "$b/mpi.csv"
python3 -B scripts/material_parallel_report.py
```

H127～H128 当时材料相关 16 项，含 4 项既有串行测试、5 项 OpenMP、6 项 MPI 与 1 项存档回放。当前同时开启两种后端另有 16 项[材料归约与负载测试](material-reduce.md)和 17 项[端行与装配复用测试](material-wall.md)。两次 `cmp` 成功时无输出。需要全量回归时去掉 `-R '^material_'`。可独立打开两个后端中的任意一个，Linux 计时器和记录回放仅在同时启用两者时构建或登记。[异常数据测试](../tests/material_parallel_records.py)在临时目录检查 13 种损坏，包括错步长、缺少跨界面传热、非有限场差、错序和失真的收敛阶。

重新生成数值验证文件。`--scale` 需要 4 个工作线程或 4 个进程，在每个时间步重新装配、核验并保留分区热量，明显慢于计时程序。下例重建三份验证记录，不写入版本库中的存档。

```bash
set -eo pipefail
b=build-matpar
h="$b/audit"
mkdir -p "$h"
for t in 1 2 4 8; do
  OMP_NUM_THREADS=$t OMP_DYNAMIC=false OMP_WAIT_POLICY=PASSIVE "$b/material_omp_tests" >"$h/omp$t.csv"
done
for p in 1 2 3 4 5; do
  mpiexec -n "$p" "$b/material_mpi_tests" >"$h/mpi$p.csv" </dev/null
done
awk 'FNR==1 && NR!=1{next}1' "$h"/omp{1,2,4,8}.csv "$h"/mpi{1,2,3,4,5}.csv >"$h/balance.csv"
python3 -B scripts/material_interface.py --build "$b" --out "$h/interface.csv"
OMP_NUM_THREADS=4 OMP_DYNAMIC=false OMP_WAIT_POLICY=PASSIVE "$b/material_omp_tests" --scale >"$h/omp-scale.csv"
mpiexec --bind-to none -n 4 "$b/material_mpi_tests" --scale >"$h/mpi-scale.csv" </dev/null
awk 'FNR==1 && NR!=1{next}1' "$h"/{omp,mpi}-scale.csv >"$h/scale.csv"
for k in balance interface scale; do
  cmp "$h/$k.csv" "evidence/material-parallel/$k.csv"
done
```

相同平台和编译配置下三次 `cmp` 均通过。不同平台如因浮点舍入或文本格式差异无法逐字节匹配，需复核前述数值阈值。复测性能前让同一组物理核心空闲，核对 `lscpu -e=CPU,CORE,SOCKET` 与 `taskset -pc $$`。运行器要求全新输出目录。重跑时换目录名，按本机拓扑修改 CPU 列表。

```bash
set -eo pipefail
b=build-matpar
out="$b/timed-$(date +%Y%m%d-%H%M%S)"
python3 -B scripts/material_parallel_run.py --build "$b" --out "$out" --cpus 8 10 12 14
cp "$b"/audit/{balance,interface,scale}.csv "$out/"
python3 -B scripts/material_parallel_report.py --data "$out" --write
python3 -B scripts/material_parallel_report.py --data "$out"
~/.venvs/science/bin/python -B scripts/material_parallel_plot.py --data "$out" --out "$out/performance.png"
```

只重画存档图时用 `--data evidence/material-parallel --out build-matpar/performance.png`。统计脚本核对时序、启动前负载、两层场差、解析解收敛阶、逐层收支与实测步长，输出每批中位数、合并中位数、P90、配对胜数和阶段计时。吞吐量 `mlups` 按每轮 $48n^2$ 个节点计入，包括定温点。
