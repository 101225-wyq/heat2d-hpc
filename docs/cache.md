# Heat2D 缓存与同步对照

[实测解读](cache-results.md) · [硬件计数原理](probe.md) · [Triad 参照](triad.md) · [质量检查](quality.md)

## 复现顺序

从项目根目录开始。需要原工程的 C++17、CMake、Ninja、OpenMP、Open MPI、Python 3 及 Matplotlib，另用 Linux 的 taskset 和 /sys。脚本只采集本机当前进程的数据，不需要 root。运行前确认机器空闲、电源模式固定；每次用新的输出目录。

```bash
./scripts/check.sh
cmake -S . -B build-cache -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DHEAT2D_COUNTERS=ON
cmake --build build-cache -j 6
ctest --test-dir build-cache --no-tests=error --output-on-failure
python3 scripts/cache_run.py build-cache build-cache/measurement --counters
~/.venvs/science/bin/python scripts/cache_report.py build-cache/measurement
```

两个构建目录相互独立。质量检查只覆盖串行，Release 含串并行与命令行测试。正式采集需要 Linux 可见至少 16 个独立核心，每个核心按允许的 CPU 列表选一个逻辑 CPU，从 1/2/4/8 到 16。taskset 限定进程范围，显式 OMP_PLACES 和 OMP_PROC_BIND=close 限定线程，GNU OpenMP 报告的多线程亲和性须与预期相符，见 affinity.log。绑定仅指 WSL 内部。环境文件记录提交、工作树、编译命令和负载。手动另记宿主电源模式、后台活动与 WSL 版本。

可单独重画，无需运行基准。复制存档的 timing.csv、triad.csv 到新目录后把目录传给 cache_report.py。若计数器权限或环境受限，保留报错并读取已完成的墙钟与 Triad 数据。可省略 CMake 的计数开关和脚本的 --counters，不会改变求解路径。不要把缺失的计数填零。核数不足可用下方小例。

## 单项运行

```bash
build-cache/heat2d_solve --depth 4 verify
build-cache/heat2d_solve --depth 3 pulse 4 5 0.0078125
OMP_NUM_THREADS=4 build-cache/heat2d_omp --local verify
build-cache/heat2d_compare serial 256 31 5
OMP_NUM_THREADS=4 build-cache/heat2d_compare omp 256 31 5
```

前两种可选优化也支持原有 sine、pulse 和 verify 接口。省略开关仍运行原始算法。compare 的参数是执行模式、内部点数 N、正步数、重复次数。serial 输出基线和深度 1/2/4/8，omp 输出原始共享交换和私有交换。保留原有 heat2d_bench 和 MPI 行交换逻辑。

## 为什么分块是正确的

[blocked.cpp](../src/blocked.cpp) 使用时间方向分块。设 b 是这块包含的时间步数，j 是从 1 开始的内部行，k 从 0 到 b−1，每次读时间层 k 的三行，写 k+1 的第 j 行。按 w=j+k 递增遍历，同一 w 下按 k 递增。以 4 个内部行、b=3 为例，表格每列从上到下执行，单元格是写入的行号。

| 更新 | w=1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| 0 → 1 | 1 | 2 | 3 | 4 | · | · |
| 1 → 2 | · | 1 | 2 | 3 | 4 | · |
| 2 → 3 | · | · | 1 | 2 | 3 | 4 |

其中 k>0 的更新依赖前一层的 j−1、j、j+1 三行，对应 w−2、w−1、w；最晚那行在同列的前一项完成。目的缓冲区覆盖 k−1 层第 j 行时，最后一次需要该旧行的相邻行更新也已完成。最外两行固定为零，无需更新。每个内点的算术和原始五点模板相同。每块结束只在奇数步时交换 vector，最后不足一块时按实际步数处理。额外空间为常数。MPI 局部块的幽灵行需要刷新，不能把此内核直接套进原先的通信循环。

[blocked_tests.cpp](../tests/blocked_tests.cpp) 覆盖 5 种宽度、4 种高度、7 种步数、6 种深度的组合。还核对最终数据地址与续算一步的结果。深度 1 走分块代码但没有跨步复用，可作为调度开销对照。深度增加会扩大活跃行的总大小，收益必须实测。

## 为什么可以减少一次同步

[openmp.cpp](../src/openmp.cpp) 的两个版本都使用一个并行区和静态行分配。原版在 omp for 结束处等待所有线程，再由 single 交换 vector 并等第二次屏障。优化版把两个底层指针 firstprivate 给每个线程，写完等待一次，各线程随后只交换自己的两个指针。并行区退出后按步数奇偶恢复 Field 状态。各线程依旧读写同两块共享内存。保留的屏障阻止读取未完成的新行。

## 实验设计与边界

- 两种规模使用相同的非对称初值、60 步、双精度和 [五点算式](../include/heat2d/solver.hpp)。每一变体各预热一次。trial 1～5 每轮起始版本轮换一次，五种串行方案各在每个位置运行一次。两种 OpenMP 方案轮流先跑，五轮的先后次数相差一次。
- [compare.cpp](../src/compare.cpp) 在同一进程从同一初场重置后用 steady_clock 计推进时间，包含线程区进出与时间层同步，排除初始化、重置和全场核对。每次都要求实际线程数正确、最大绝对差 ≤1e−12。加速比取同规模同线程数的原版时间中位数除以变体时间中位数。不同初场、绑定或测试轮次不混作基线。
- 单独启动探针分别测原版和深度 4，五轮交替先后，按更新数归一。Triad 使用三块 8388608 个 double 的数组，合计 192 MiB，16 遍。通用缓存事件、流式逻辑带宽和求解器墙钟来自不同实验。

## 加长复核与数据审计

下列加长命令针对本机逻辑 CPU 0,2,…,30 各属不同核的布局。换主机先用 `lscpu -e=CPU,CORE` 核对并调整 scripts/confirm.sh 的 CPU 列表和检查规则。该脚本要求新的输出目录，默认不采计数，指定 --counters 时需启用探针。单线程测试仅绑定 CPU 0。

```bash
scripts/confirm.sh build-cache build-cache/measurement/confirmation --counters
python3 scripts/check_records.py build-cache/measurement
```

confirm.sh 保留原版基线，将 2048² 串行试验拉长到 120 步、5 轮，16 线程试验拉长到 300 步、10 轮，两种 OpenMP 版本各先跑 5 次。另测 60 步时原版和深度 8 的通用事件。check_records.py 按保存的试验规格检查输入并复算加长对照及两次探针结果，要求计数文件齐全。只复算交付数据可直接运行 `python3 scripts/check_records.py evidence/cache`。

完整严格警告验证可在上述 CMake 命令中改用 build-strict，附加 `-DCMAKE_CXX_FLAGS='-Wall -Wextra -Wpedantic -Werror'`，对该目录编译并执行 CTest。串行质量检查 6 项，首版 OpenMP+MPI 完整构建 26 项，加入[混合并行](hybrid.md)后为 33 项，再加入[等待和带宽诊断](hybrid-wait.md)后为 37 项，加入[行分配与局部性对照](hybrid-balance.md)后为 45 项，加入[自适应调度](hybrid-adaptive.md)后为 54 项，加入[V2 及对照](hybrid-selection.md)后为 58 项，加入[短算例预算](hybrid-budget.md)后为 63 项，加入[两步分块与波动复测](hybrid-stability.md)后为 70 项，加入[四步分块与长尾复测](hybrid-tail.md)后为 72 项，Linux 加入[逐轮诊断和分行反馈](hybrid-rounds.md)后为 75 项，加入[调度频率对照](hybrid-cadence.md)后为 81 项，加入[八步调整时点和上限](hybrid-front.md)后为 87 项，加入[进程与线程换位](hybrid-position.md)后为 89 项，加入[慢轮恢复实验](hybrid-recovery.md)后为 90 项，加入[独立 MPI 作业对照](hybrid-isolation.md)后为 91 项，加入[热身成本对照](hybrid-warmup.md)后为 92 项，加入[批量求解对照](hybrid-batch.md)后为 93 项，加入[初值分发](hybrid-init.md)后为 95 项，加入[串行 Neumann 边界](neumann.md)后为 98 项，加入[串行 Robin 对流换热](robin.md)后为 103 项，加入[串行混合边界](mixed.md)后为 109 项，加入[OpenMP 与 MPI 混合边界](mixed-parallel.md)后为 120 项，加入[混合边界联合并行](mixed-hybrid.md)后为 127 项，加入[混合边界通信重叠](mixed-overlap.md)后为 130 项，加入[分段通信进展](mixed-progress.md)后为 133 项，加入[低开销通信进展](mixed-light.md)后为 140 项，加入[小网格等待分析](mixed-tail.md)后为 147 项，加入[进程和线程绑定](mixed-pin.md)后为 148 项，加入[相邻进程等待追踪](mixed-wave.md)后为 151 项，加入[双线程同步与传播起点](mixed-barrier.md)后为 154 项，加入[线程 CPU 时间和独立行优化](mixed-cpu.md)后为 157 项，加入[虚拟处理器观测和切口行优化](mixed-irq.md)后为 160 项，加入[切口与水平边界分项对照](mixed-factor.md)后为 165 项，加入[切口完成采样和行分配](mixed-cut.md)后为 168 项，加入[固定轮询与内外侧移交试验](mixed-split.md)后为 188 项，加入[接收确认与外侧非对称移交](mixed-arrival.md)后为 192 项，加入[相邻步追踪与双线程同步](mixed-handoff.md)后为 198 项，加入[连续窗口和发送顺序](mixed-onset.md)后为 206 项，加入[串行非均匀网格](nonuniform.md)后为 211 项，加入[非均匀网格 OpenMP 与 MPI](nonuniform-parallel.md)后为 222 项，加入[非均匀网格性能及分区热量检查](nonuniform-scale.md)后为 224 项，加入[非均匀网格混合推进与四核回放](nonuniform-hybrid.md)后为 233 项，加入[串行多材料与体热源](material.md)后为 237 项，加入[串行后向 Euler 和稀疏求解](implicit.md)后为 241 项，加入[相同精度性能对照和三种预条件审计](accuracy.md)后为 246 项，加入[纵向线预条件与加密方向对照](direction.md)后为 250 项，加入[双向组合与块预条件](dual.md)后为 259 项，加入[自适应分块与位置对照](pair.md)后为 264 项，加入[可变块长与连续加密](variable.md)后为 269 项，加入[预条件器自动选型](selector.md)后为 274 项，加入[双阈值与扫线方向](tune.md)后为 278 项，加入[首扫成本预测](cost.md)后为 283 项，加入[强连接位置与长度](geometry.md)后为 288 项，加入[时间步和初温](transient.md)后为 293 项，加入[多材料并行](material-parallel.md)后为 305 项，加入[材料归约与负载分析](material-reduce.md)后为 321 项，加入[物理端行与系数复用](material-wall.md)后为 338 项，加入[不可变算子](material-operator.md)后为 344 项，将五个混合边界测试按通信策略分组后为 359 项（本机串行配置 85 项）。回归中的 cache_records 在临时目录篡改 CSV 以验证拒绝逻辑，不会覆盖存档。
