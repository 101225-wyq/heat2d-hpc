# Heat2D

**经过数值验证的现代 C++ 二维并行热传导求解器**

[![C++ verification on main](https://github.com/101225-wyq/heat2d-hpc/actions/workflows/ci.yml/badge.svg?branch=main&event=push)](https://github.com/101225-wyq/heat2d-hpc/actions/workflows/ci.yml?query=branch%3Amain+event%3Apush)
[![License](https://img.shields.io/github/license/101225-wyq/heat2d-hpc)](LICENSE)
[![Latest release](https://img.shields.io/github/v/release/101225-wyq/heat2d-hpc)](https://github.com/101225-wyq/heat2d-hpc/releases/latest)

[技术文档站](https://101225-wyq.github.io/heat2d-hpc/) · [English](README.md) · [三个完整示例](docs/examples.md) · [科学计算图集](docs/gallery/README.md) · [中文技术指南](docs/guide.zh-CN.md) · [持续验证](docs/ci.md) · [路线图](ROADMAP.md) · [下载版本](https://github.com/101225-wyq/heat2d-hpc/releases/latest)

Heat2D 用 C++17 求解矩形域内的二维非稳态热传导。从一次可以手算的五点差分更新开始，改变材料、边界条件或并行方式，逐点检查温度场，再用独立热量收支核对计算结果。

![方板上两个热斑扩散及中心线温度变化](docs/gallery/evolution.gif)

*65 × 65 个节点，400 步显式推进。动画的 41 帧均与独立的 NumPy 实现逐点核对。[重新生成动画](docs/gallery/README.md#transient-solution)*

## 快速开始

先按 [Linux 安装指南](docs/install.md)下载并校验 v0.1.0，或获取当前 main，再从源码根目录执行。Ubuntu 24.04 需要 `g++ cmake ninja-build python3`。构建要求 CMake 3.22+ 和 C++17。建议为示例和测试安装 Python 3.10+。单独运行 C++ 求解器无需 Python。

```bash
cmake -S . -B build-serial -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_REQUIRE_PYTHON_TESTS=ON
cmake --build build-serial -j 4
build-serial/heat2d_solve pulse 4 1 0.0078125
build-serial/heat2d_solve verify build-serial/validation
python3 -B scripts/examples.py --build build-serial
ctest --test-dir build-serial -j 2 --no-tests=error --output-on-failure
```

构建后的第一条求解命令打印 5 × 5 个节点。每轴四个区间，间距为 ¼，热扩散率为 1，Δt = 1/128。一步后应为**中心 0.5，四个相邻点各 0.125，其他节点均为 0**。可与[预期温度场](evidence/pulse.csv)逐点核对。上面的串行配置注册 85 项测试。

`verify build-serial/validation` 将 `convergence.csv` 和 `field.csv` 写入该目录，已有同名文件会被覆盖。省略目录可在终端查看收敛表。当前 main 完整构建后支持[安装到个人目录](docs/install.md#4-install-under-your-own-account)。

## 示例算例

| 问题 | 完整示例 | 独立检查 |
|---|---|---|
| 更新时是否只读取了旧温度？ | [单点热脉冲](docs/examples.md#1-a-single-hot-node) | 手算与不稳定步长拒绝 |
| 热量如何穿过导热率突变处？ | [双层复合材料](docs/examples.md#2-two-materials-and-an-internal-heat-source) | 100 步后用有理数运算的一维参考解核对 18 个节点 |
| 并行开销在本机有多大？ | [串行、OpenMP 与 MPI](docs/examples.md#3-one-grid-three-execution-modes) | 先核对全场，再重复计时 |

**[20 W 铝板边缘冷却](https://101225-wyq.github.io/heat2d-hpc/)**　两种冷却强度下，板的平均温度都低于 45 °C，仅有一种能把前 8 秒的热点也控制在这条示例限值以内。在当前 main 上[复算案例](docs/cooling-plate.md)、[核对连续方程全场解](docs/plate-series.md)或[生成本地复现报告](docs/reproduction.md)。v0.1.0 尚未包含这些研究脚本。

[双层板科研算例](docs/research-case.md)适用于当前 main。将热壁温度从 100 °C 改为 60 °C，导出 CSV，比较四档时间步长下的储热量、热收支和时间收敛阶。

可将温度与实际网格坐标[导出为 VTK 文件](docs/paraview.md)，再用 ParaView 查看。

## 主要功能

控制方程为 $C\,\partial_t T=\nabla\cdot(k\nabla T)+Q$。基础求解器使用有限差分。材料求解器对节点控制体做热流平衡，每个内部面用两侧半间距热阻串联求面热导。

| 问题 | 数值方法 | 已实现的执行方式 |
|---|---|---|
| 均匀网格、零温 Dirichlet 边界 | 显式 Euler、双缓冲，可选 x86 SIMD 与缓存实验 | 串行、OpenMP、MPI、MPI + OpenMP |
| Dirichlet、Neumann、Robin 混合边界 | 均匀或按轴拉伸网格，显式角点处理和稳定性检查 | 串行、OpenMP、MPI、MPI + OpenMP |
| 空间变化的固定物性与体积热源 | 显式，MPI 可选[不可变算子](docs/material-operator.md) | 串行、OpenMP、MPI |
| [隐式多材料求解](docs/implicit.md) | 后向 Euler、对称稀疏系统、PCG、对角与扫线和分块预条件器 | 串行 |

示例采用合成数据，材料之间假设理想接触。尚未通过实物测量标定，也未验证多节点扩展性。

## 数值验证

单位正方形四边零温，初始正弦乘积模态按 $\exp(-2\pi^2 t)$ 衰减。固定 $t=1/64$，每轴从 16 个区间加密到 128 个区间，最大误差由 **3.64805 × 10⁻⁴** 降到 **5.68705 × 10⁻⁶**。取 Δt = h²/8，最后两级联合收敛阶为 **2.00016**。前向 Euler 的时间精度仍为一阶。

[收敛表](evidence/convergence.csv) · [解析解对照](docs/gallery/README.md#verification) · [材料界面与热量收支](docs/material-parallel.md)

## 并行计算

额外安装 `openmpi-bin libopenmpi-dev`。以普通用户运行，至少需要两个 MPI 进程槽。最后一条命令使用两个进程，每进程两个线程。

```bash
cmake -S . -B build-par -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DCMAKE_CXX_FLAGS=-ffp-contract=off
cmake --build build-par -j 4
python3 -B scripts/examples.py --build build-par --parallel
mpirun --bind-to none -n 2 build-par/heat2d_hybrid --threads 2 verify
```

MPI 按行分区，在每步更新前交换与相邻进程交界的温度行。混合并行由主线程调用 MPI。见[分区示意图](docs/gallery/decomposition.png)和[混合并行设计](docs/hybrid.md)。

## 性能实测

单机 Ryzen 9 8945HX，WSL2 Ubuntu 24.04，GCC 13.3（`-O3 -ffp-contract=off`），Open MPI 4.1.6。**1,024² 个内部点，192 步**。各并行布局使用同一组八个物理核。表中为热身后五次推进的中位耗时，单位 ms。正序与反序分别以本批次串行结果为基准。

| 执行方式 | 进程 × 每进程线程 | 正序 | 反序 |
|---|---:|---:|---:|
| 串行 | 1 × 1 | 309.30 | 308.08 |
| OpenMP | 1 × 8 | 44.47 | 40.16 |
| MPI | 8 × 1 | 42.94 | 45.25 |
| 混合 | 2 × 4 | 48.24 | 50.25 |
| 混合 | 4 × 2 | 53.93 | 70.55 |

执行顺序改变后，表中最快的布局也发生了变化。4 × 2 混合布局在两批中均慢于纯 OpenMP。[原始计时](evidence/hybrid/raw.csv) · [环境信息](evidence/hybrid/environment.txt) · [完整布局](docs/hybrid.md) · [强扩展曲线](docs/gallery/scaling.png)

## 软件架构

[网格与温度场](include/heat2d/) → [串行更新](src/solver.cpp) → [OpenMP](src/openmp.cpp) 或 [MPI 分区](src/mpi_domain.hpp)。各显式材料后端共享[行计算内核](src/material.cpp)。[正确性测试](tests/)与[性能驱动程序](tools/)分开。[架构图](docs/gallery/architecture.png)

## 复现与文档

- [构建配置与测试数量](docs/ci.md)覆盖 GCC、Clang、Sanitizer 及独立的全量并行回归。[GitHub Actions 运行记录](https://github.com/101225-wyq/heat2d-hpc/actions/workflows/ci.yml)列出对应提交和测试配置。
- [实验数据清单与归档](docs/evidence.md)介绍原始计时复核方法。硬件相关实验见[缓存](docs/cache.md)、[SIMD](docs/simd.md)和 [Roofline](docs/roofline.md)。
- [完整中文技术指南](docs/guide.zh-CN.md)保留历次实验命令。[两页技术报告](output/pdf/Heat2D.pdf)介绍首版求解器。项目开发使用了 AI 辅助。

## 路线图

[公开路线图](ROADMAP.md)列出了独立复现的验收标准和多节点测试计划。欢迎在另一台 Linux 主机运行任一示例，通过[复现模板](https://github.com/101225-wyq/heat2d-hpc/issues/new?template=reproduction.md)记录工具链、命令和实测误差。

## 参与贡献

见[贡献说明](CONTRIBUTING.md)和[安全报告流程](SECURITY.md)。欢迎准备最小合成算例和独立数值验证。

## 引用

请按 [CITATION.cff](CITATION.cff) 引用作者 **101225-wyq**，同时记录实际使用的 Git 提交、输入及构建选项。

## 许可证

版权所有 © 2026 101225-wyq。Heat2D 采用 [MIT 许可证](LICENSE)。第三方依赖和技术报告中嵌入的字体沿用各自的许可条款。
