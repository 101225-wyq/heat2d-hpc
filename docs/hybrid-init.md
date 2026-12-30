# 最后一轮批处理优化 · 初值生成与分发

**2026-12-26 · H55**　固定一个 MPI 作业顺序处理六个不同初值，比较集中生成和各进程直接生成。**对于本机上的解析初值，采用本地生成。** 关注吞吐量时可用 `factor`，它在本轮的中位数最低。关注 P90 时，两种本地实现十分接近。原有不传模式的入口仍保留，读取外部温度数据时不能照搬去掉分发的做法。

## 与上轮可执行文件直接比较

**六例端到端中位耗时从 3798.74 ms 降至 2616.12 ms，缩短 31.13%。** P90 从 4078.08 ms 降至 2771.74 ms，缩短 32.03%。按总时间中位数换算，吞吐率从 1.58 提高到 2.29 例/s，达到原来的 1.45 倍。准备阶段中位时间从 1632.67 降至 577.21 ms。全部 16 对均有净收益。这里包含启动、求解、两层汇集、逐点验证和退出。

拆分分配与生成两段时，`scatter` 调整了缓冲分配顺序，生成代码也移到公用函数，可能改变编译器优化。为避免高估改进，另做 16 个配对区组，在相同环境中交替执行 [H53 旧版](hybrid-batch.md) 原始二进制与本次 `factor`。旧程序负责在计时外生成两边共用的串行参考。旧版和新版各先跑 8 次，每条队列独立启动。两份二进制的 Git blob 值分别与 H53 和 H55 主试验的记录相符。见[配对表](../evidence/hybrid-init/confirm/pairs.csv)、[旧版信息](../evidence/hybrid-init/confirm/original.txt)和[新版信息](../evidence/hybrid-init/confirm/factor.txt)。

## 同一程序内拆分成本

![三种方案在六例队列上的端到端耗时与准备成本](../evidence/hybrid-init/init.png)

每种方案 24 条队列。时间单位为 ms，吞吐率为 6000 除以六例总时间中位数。表中最后五列是每条队列先累加六例、再对 24 条队列取算术均值。

| 初值方案 | 总时间中位数 | P90 | 例/s | 准备合计 | 分配等 | 生成 | Scatterv | 屏障 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| scatter 集中生成 | 4277.92 | 4533.80 | 1.403 | 2095.53 | 988.44 | 1064.07 | 42.93 | 0.09 |
| local 各进程直接生成 | 2675.59 | 2781.09 | 2.242 | 670.13 | 536.91 | 133.03 | 0 | 0.19 |
| factor 本地复用正弦值 | 2606.47 | 2787.74 | 2.302 | 576.40 | 549.63 | 26.59 | 0 | 0.18 |

- **主要收益来自本地生成。** 两种本地方案分别在 24/24 个区组中快于集中生成。`factor` 相对 `scatter` 总时间中位数下降 39.07%，P90 下降 38.51%。准备时间均值下降 72.49%，节省 1519.13 ms，占平均总节省的 91.54%。分配等少用 438.81 ms，初值计算少用 1037.48 ms，直接省去的 `MPI_Scatterv` 仅为 42.93 ms。
- **减少三角函数计算的额外收益受执行顺序影响。** `factor` 相对 `local` 生成时间均值下降 80.01%，总时间中位数下降 2.58%，P90 却上升 0.24%。配对胜数只有 13/24。`factor` 先跑时赢 9/12，配对节省中位数为 170.20 ms，后跑时赢 4/12，中位数多用 63.93 ms。两者的准备阶段都缩短了，求解、核验等开销的波动部分抵消了收益。该数据不足以声称复用正弦值能稳定改善尾部耗时。
- **本轮停止微调。** 固定布局、八步分块、反馈时点与校验标准不变。无需为这个实验更改通用求解器。下一阶段用[非齐次 Neumann 边界](neumann.md)扩展可求解的问题。

## 如何保证对照公平

沿用 WSL2 Ubuntu 24.04、Ryzen 9 8945HX、Windows 平衡、GCC 13.3、Open MPI 4.1.6。`-O3 -DNDEBUG -ffp-contract=off`，显式 SIMD 关闭。4 MPI × 2 OpenMP，front 上固定 CPU 0、2、4、6、8、10、12、14，逐例检查布局。2048² 内点，每例推进 96 步，`adaptive-block8` 在第 8、24 步反馈。同一条队列始终做六次分配、初值生成、求解、双层汇集与全场核验。没有额外热身，也没有跨例复用温度场。启动前检查 0.5 秒内平均忙碌率 ≤5%、最高 ≤25%，并检查换页。详见[环境](../evidence/hybrid-init/environment.txt)。

[主实验](../scripts/init_run.py)按种子 55 打乱三种方案的全部六种排列，重复四轮。端到端时钟从 Python 启动前到接收全部输出并完成绑核检查，包含 MPI 初始化与退出。假设单机共享 `CLOCK_MONOTONIC`。rank 0 进入每例后依次标记分配、生成、分发、准备屏障结束的时间。分配包含分区、扩散数及场的零初始化，生成包含热点写入和 `factor` 的查表准备，屏障可能包含等待其他 rank 的时间。各段由 rank 0 的连续时间戳相减，其他进程的计算会与这些阶段重叠，不能据此读出累计 CPU 时间。没有分发的模式直接复用生成时间戳，分发耗时精确为零。P90 采用线性插值。

[原始数据](../evidence/hybrid-init/raw.csv)按 group、launch、mode、job、每例的 prepare 与 case 排列。可从[逐例](../evidence/hybrid-init/cases.csv)、[逐队列](../evidence/hybrid-init/queues.csv)、[汇总](../evidence/hybrid-init/summary.csv)、[顺序和逐区组剔除](../evidence/hybrid-init/effects.csv)复核结论。[独立旧版对照](../scripts/init_confirm.py)保留原始的 [H53 格式](../evidence/hybrid-init/confirm/raw.csv)，旧程序不记录拆分时间。

## 从局部下标恢复全局坐标

先读 [Partition](../src/mpi_domain.hpp) 和[批处理驱动](../tools/hybrid_batch.cpp)，再看 [generate](../tools/batch_initial.hpp)。

1. `offsets[rank]` 按 double 元素计，除以带边界的列数得到全局首行 `first`，从 1 开始。局部内点 `j` 对应全局行 `first+j−1`。纵坐标分母始终为全局 `ny+1`，包括非整除分区。
2. 每个 rank 的两个 OpenMP 线程静态分行，只写本地拥有的行。基准场的横向正弦项只依赖列，`factor` 在每个 rank 每例预存横坐标与正弦值，纵向正弦项每行计算一次。保持乘法次序不变。
3. 本例的热点全局行减去 `first` 再加 1 得到局部行，只有拥有它的进程负责写入。两侧物理边界、Halo 和备用层仍为零。求解器照常交换 Halo，最终仍向 rank 0 汇集两层结果。

## 验证与复现

> `git archive c964821` 的旧程序对照需要原开发历史。当前快照可直接回放存档，详见[复现范围](evidence.md#snapshot-scope)。

[验证记录](../evidence/hybrid-init/validation.log)包含 30 个全场、240 个局部分区的初值对照，覆盖单行、多行、非整除、热点靠近分界线的情形。主实验 432 次和独立复测 192 次求解，第 96、95 步全场与串行参考的最大绝对差均为 0。另用 [DST-I](../tests/batch_modes.py) 对六例的两个时间层独立计算，最大绝对差 5.77×10⁻¹⁵。现场测试另覆盖 4094 × 513 内点。回放器拒绝缺例、错序、无效 CPU、非零误差、时钟回退和多计的分发区间。

只需回放时用 Python 3.10+。图表另需 Matplotlib 与中文字体，现场 DST-I 校验使用 NumPy 和 SciPy。在 Heat2D 根目录执行。

```bash
(
  set -e
  d=evidence/hybrid-init
  out=build-hybrid/replay-init
  python3 -B scripts/init_report.py "$d" "$out"
  python3 -B scripts/init_confirm.py "$d/confirm" "$out/confirm"
  python3 -B tests/init_records.py -v
  ~/.venvs/science/bin/python -B scripts/init_plot.py "$out" "$out/init.png"
  for f in cases.csv queues.csv summary.csv effects.csv confirm/pairs.csv; do
    cmp "$d/$f" "$out/$f"
  done
)
```

现场采集需要与[批量实验](hybrid-batch.md)相同的 Linux 工具和 CPU 条件。新目录保存独立记录，`--power` 只记录电源模式，需按机器实际情况填写。复测旧版需本地有提交 `c964821`，命令只解包指定提交，不切换分支。在当前构建与旧版构建都完成后，暂停其他负载再开始测量。

```bash
(
  set -eo pipefail
  flags=(-G Ninja -DCMAKE_BUILD_TYPE=Release -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON
         -DHEAT2D_SIMD=OFF "-DCMAKE_CXX_FLAGS=-Wall -Wextra -Wpedantic -Werror -ffp-contract=off")
  b=build-hybrid
  cmake -S . -B "$b" "${flags[@]}"
  cmake --build "$b" -j 4 --target hybrid_batch batch_initial
  "$b/batch_initial"
  python3 -B tests/init_live.py "$b" --full-size
  ~/.venvs/science/bin/python -B tests/batch_modes.py "$b"
  trial=$(mktemp -d "$b/init.XXXXXX")
  echo "$trial"
  mkdir "$trial/old"
  git archive c964821 | tar -x -C "$trial/old"
  cmake -S "$trial/old" -B "$trial/old/build" "${flags[@]}"
  cmake --build "$trial/old/build" -j 4 --target hybrid_batch
  d="$trial/data"
  python3 -B scripts/init_run.py "$b" "$d" --power 'Windows Balanced'
  python3 -B scripts/init_report.py "$d" "$d"
  python3 -B scripts/init_confirm.py "$d/confirm" "$d/confirm" \
    --builds "$trial/old/build" "$b" --power 'Windows Balanced'
  ~/.venvs/science/bin/python -B scripts/init_plot.py "$d" "$d/init.png"
)
```

要在原有批量示例中单独选择新路径，将[末尾的双例调试命令](hybrid-batch.md)中的 `[*cmd, "3", "2"]` 改成 `[*cmd, "3", "2", "factor"]`。省略模式时输出格式和原有集中生成逻辑保持兼容。
