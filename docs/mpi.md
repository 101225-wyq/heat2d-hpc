# H05 · 按行分区的 MPI 求解器

以下命令在 WSL Ubuntu 24.04 普通用户、GNU C++ 13.3、Open MPI 4.1.6 上验证。需要 MPI C++ 开发文件、启动器和至少四个可用进程槽。单独构建目录避免覆盖串行构建。

```bash
# 从当前源码根目录运行
cmake -S . -B build-mpi -G Ninja -DCMAKE_BUILD_TYPE=Release -DHEAT2D_MPI=ON
cmake --build build-mpi --target heat2d_mpi heat2d_solve
ctest --test-dir build-mpi -R '^mpi_' -V --no-tests=error
```

## 2026-12-26 扩展

默认路径使用 advance 更新本地子域。开启 HEAT2D_SIMD 后，加入 `--simd` 可在每次交换后调用一次 auto256。两种路径都支持 `verify`。原来的四整数计时入口保留。多进程分段分析、编译开关和同批原始记录见 [统一对照](unified.md)。

`--exchange blocking|immediate|split|overlap` 选择幽灵行交换与计算的顺序，可与 `--simd` 组合。省略时沿用两次 Sendrecv。以下源码说明按默认路径展开。非阻塞路径的单行处理、分区图、计时对照及复算命令见 [MPI 重叠实验](overlap.md)。

## 输入和全场核对

用 `pulse` 或 `sine` 后接区间数 N、步数和 Δt。与串行程序一致，N 在 2 至 8192 之间，单位方形每边 N+1 个节点，步数可为零，扩散系数为 1，四边为零，Δt 须正且满足稳定性。进程数不能超过内部行数 N−1。指定算例时只计算分布式结果，由进程 0 输出全场 CSV。可用下列命令与串行逐字节比较。

```bash
mpirun -n 3 build-mpi/heat2d_mpi sine 8 17 0.001 > build-mpi/mpi.csv
build-mpi/heat2d_solve sine 8 17 0.001 > build-mpi/serial.csv
cmp build-mpi/mpi.csv build-mpi/serial.csv
```

## 源码阅读顺序

从 [src/mpi.cpp](../src/mpi.cpp) 的 main 和 run 跟到 [mpi_domain.hpp](../src/mpi_domain.hpp) 中的 Partition、advance_local、exchange，再跟到 [update_row](../include/heat2d/solver.hpp)。

1. 只在内部行分配工作，余数从低编号进程开始每进程多给一行。进程 0 用 Scatterv 分发含左右边界的整行。counts 和 offsets 均按 double 元素计数，offsets 跳过全局上边界。
2. 每个进程各有两块 Field 存储。局部首末各留一个幽灵行，保存邻居在同一时刻的数据。两个方向使用不同的消息标签。最外侧与 MPI_PROC_NULL 通信，接收缓冲区保持初始零值。
3. 两次 Sendrecv 结束后逐行更新内部点，再交换缓冲区。每步重取指针。只拥有一行时，两次发送读取同一行，两次接收写入不同位置。
4. Gatherv 只回收各进程拥有的行，进程 0 的上下物理边界保持为零。全局场集中在进程 0，内存和回收成本会限制大规模使用。

```text
                 上邻居
       ↑ 发首行         ↓ 收末行
       │             ┌─────────────┐
       │             │ 上幽灵行     │
       └─────────────│ 本地首行     │
                     │ 本地内部行   │
       ┌─────────────│ 本地末行     │
       │             │ 下幽灵行     │
       │             └─────────────┘
       ↓ 发末行         ↑ 收首行
                 下邻居
```

## 回归与计时

无参数时运行两组偏心脉冲回归，检查全场绝对最大差 ≤ 1e−12。2026-12-21，Release 构建中 CTest 的 MPI 子集 5/5 通过。1 至 4 进程分别测试 7 个内部行推进 5 步和每进程仅有一行推进 4 步，8 次全场差均为 0。3 进程额外断言余数分配和偏移量。2 进程计算 1 个内部行时须非零退出并报告 `more MPI ranks than interior rows`。单纯启动失败不会通过负例。三进程的 `sine 8 17 0.001`、`pulse 4 1 0.0078125`、`pulse 19 0 0.00001` 与串行 CSV 逐字节相同。

```bash
mpirun -n 3 build-mpi/heat2d_mpi 23 7 13 3
```

四个整数参数依次为横向和纵向内部点数、推进步数、计时重复次数。初值和步长见 [experiment.hpp](../include/heat2d/experiment.hpp)。先预热一次，每次从同一局部初值重置，Barrier 后按进程用 MPI_Wtime 计时，包含幽灵行通信与更新。MPI_Reduce 取最大用时。初值分发、场重置、计时归约、全场汇总、串行对照和输出均在计时区外。进程 0 输出 repeat、seconds、max_abs_diff，预热和所有重复均核对全场。上方小例实测三次最大差均为 0，仅检验接口，不据此评价加速比。

若 CTest 超时，先单跑 `mpirun -n 1 build-mpi/heat2d_mpi`，再排查进程槽、两个方向的标签与相邻进程号。误差超限时检查分区偏移、幽灵行更新时间和交换后的指针。单机结果仅适用于当前机器与启动配置。可结合[分区图](../evidence/overlap/partition.svg)逐行核对。
