# H06 · 固定问题规模的强扩展实验

在 WSL 的 Heat2D 项目根目录使用 Release 构建，开启 OpenMP 和 MPI。先按 README 构建并跑通串行、OpenMP、MPI 正确性测试，再开始计时。运行需要 Ninja、Open MPI、Python 和 Matplotlib。

## 采集和重画

以下小例检查完整流程。主动选择空闲时段并固定电源模式。确保可用核心足够，且 MPI 进程数不超过内部行数。

```bash
source ~/.venvs/science/bin/activate
python scripts/bench.py run build-release build-release/trial \
    --sizes 256 512 --steps 30 --workers 1 2 4 --repeats 5
python scripts/bench.py plot build-release/trial
```

省略四个可选参数时使用每边 1024、2048 个内部点，50 步，1、2、4、8、16 个执行单元，每组重复 5 次。规模不含边界，和正弦验证中的区间数不同。先试跑，若秒数太短、波动大，就统一增加步数，改用新目录采集。不允许在已有 raw.csv 上续写。

## 数据与判断

- `raw.csv` 每个重复一行。cases 和 repeats 分别记录计划总组数与每组重复数，重画时据此检查是否缺组或缺行。记录 Git 版本、编译器、Ninja 目标及其依赖使用的主要编译选项合集、后端、规模、步数、进程与线程数、请求的绑定方式、秒数和最大绝对差。serial 按行，column 按列，二者各使用单线程。OpenMP 使用 OMP_DYNAMIC=false、OMP_PLACES=cores、OMP_PROC_BIND=close。MPI 使用 mpirun --bind-to core。绑定策略需结合机器复核。
- `environment.txt` 记录 WSL 内核、CPU、MPI、前后负载等。另行记录 Windows 电源模式和同期任务。若源码有改动导致提交号带 +dirty，归档前另存差异或提交后重测。
- C++ 程序先预热一次，各重复重置初场。只计推进所需的计算、通信与同步，排除初始化、结果汇总和核对。MPI 取各进程推进时间的最大值。若全场最大绝对差超过 1e−12、样本不全或计时非法，脚本报错。失败时保留已写的原始样本，换目录完整复跑。
- `summary.csv` 汇总中位数和最小、最大秒数。吞吐量按内部点数乘步数除以中位秒数计算。固定规模的加速比用 serial 中位时间除以当前组中位时间，效率再除以执行单元数。保留单线程 OpenMP 与单进程 MPI 开销。
- `scaling.png` 用同一串行中位数作基准，阴影表示对应组最大和最小秒数换算的加速比范围。小例只能验证流程。若加速趋缓，先检查计时散布和线程绑定，带宽瓶颈需要另行验证。
- `plot` 仅读取 raw.csv，重建汇总及图，不会启动求解。详见[基准实现](../scripts/bench.py)。
