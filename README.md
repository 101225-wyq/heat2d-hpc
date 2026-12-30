# Heat2D

**A Verified Parallel Heat Conduction Solver in Modern C++**

[![C++ verification on main](https://github.com/101225-wyq/heat2d-hpc/actions/workflows/ci.yml/badge.svg?branch=main&event=push)](https://github.com/101225-wyq/heat2d-hpc/actions/workflows/ci.yml?query=branch%3Amain+event%3Apush)
[![License](https://img.shields.io/github/license/101225-wyq/heat2d-hpc)](LICENSE)
[![Latest release](https://img.shields.io/github/v/release/101225-wyq/heat2d-hpc)](https://github.com/101225-wyq/heat2d-hpc/releases/latest)

[Technical guide](https://101225-wyq.github.io/heat2d-hpc/) · [简体中文](README.zh-CN.md) · [Examples](docs/examples.md) · [Figure gallery](docs/gallery/README.md) · [Experiment guide](docs/guide.zh-CN.md) · [Verification workflow](docs/ci.md) · [Roadmap](ROADMAP.md) · [Download](https://github.com/101225-wyq/heat2d-hpc/releases/latest)

Heat2D solves transient conduction on rectangular grids in C++17. Start with a five-point update small enough to check on paper. Then change the materials, boundary conditions or execution model and check whether the temperature field and heat budget still agree.

![Computed evolution of two hot spots on a square plate with a midline temperature profile](docs/gallery/evolution.gif)

*Two hot spots, 65 × 65 nodes, 400 explicit steps. Each of the 41 frames is checked against an independent NumPy update. [Rebuild the animation](docs/gallery/README.md#transient-solution).*

## Quick start

[Install on Linux](docs/install.md) to download and check v0.1.0 or get current main. Run from the source root. On Ubuntu 24.04 install `g++ cmake ninja-build python3`. The build needs CMake 3.22+ and C++17. Python 3.10+ is recommended for the examples and test suite. The C++ solver runs without Python.

```bash
cmake -S . -B build-serial -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_REQUIRE_PYTHON_TESTS=ON
cmake --build build-serial -j 4
build-serial/heat2d_solve pulse 4 1 0.0078125
build-serial/heat2d_solve verify build-serial/validation
python3 -B scripts/examples.py --build build-serial
ctest --test-dir build-serial -j 2 --no-tests=error --output-on-failure
```

The first command after the build prints a 5 × 5 grid. Four intervals give spacing ¼. With diffusivity 1 and Δt = 1/128, one step leaves **0.5 at the center, 0.125 at each of four neighbors and zero elsewhere**. Check all 25 nodes against [the expected field](evidence/pulse.csv). The serial configuration above registers 85 tests.

`verify build-serial/validation` writes `convergence.csv` and `field.csv` there, replacing existing files. Run `verify` without a directory to print the table. On current main, [install the binaries under your account](docs/install.md#4-install-under-your-own-account) after the full build.

## Example cases

| Question | Worked example | Independent check |
|---|---|---|
| Does the update read only the old temperature? | [Single hot node](docs/examples.md#1-a-single-hot-node) | Hand calculation and unstable-step rejection |
| Does heat cross a conductivity jump correctly? | [Two-layer plate](docs/examples.md#2-two-materials-and-an-internal-heat-source) | 18 nodes against a rational 1D reference after 100 steps |
| What does parallelism cost on this machine? | [Serial, OpenMP and MPI](docs/examples.md#3-one-grid-three-execution-modes) | Full fields first, then repeated timings |

**[20 W cooling plate](https://101225-wyq.github.io/heat2d-hpc/)** · The mean temperature stays below 45 °C with both cooling options. Only one keeps the hot spot below that illustrative limit for eight seconds. [Run the case](docs/cooling-plate.md) on current main, check the [continuous solution](docs/plate-series.md) or [prepare a local reproduction report](docs/reproduction.md). These studies postdate v0.1.0.

[Research example on current main](docs/research-case.md) · Change the hot wall from 100 to 60 °C, export CSV results, estimate the temporal order and close the heat budget at four time steps.

[Export a rectilinear VTK grid](docs/paraview.md) to inspect temperatures in ParaView.

## Key features

The model is $C\,\partial_t T=\nabla\cdot(k\nabla T)+Q$. The basic solver uses a finite-difference stencil. The material solver balances fluxes over nodal control volumes and combines the two half-cell resistances at each face.

| Problem | Methods | Implemented backends |
|---|---|---|
| Uniform grid, zero Dirichlet walls | Explicit Euler, double buffers, optional x86 SIMD and cache experiments | Serial, OpenMP, MPI, MPI + OpenMP |
| Mixed Dirichlet, Neumann and Robin walls | Explicit corner treatment and stability checks on uniform or axis-stretched grids | Serial, OpenMP, MPI, MPI + OpenMP |
| Spatially varying static materials and volumetric sources | Explicit, with optional [immutable operators](docs/material-operator.md) in MPI | Serial, OpenMP, MPI |
| [Implicit material model](docs/implicit.md) | Backward Euler, symmetric sparse system, PCG with diagonal, line and block preconditioners | Serial |

These are synthetic verification problems. The examples assume ideal material contact. No calibration against physical measurements or multi-node scaling has been established.

## Numerical verification

On a unit square with zero walls, the initial sine product decays by $\exp(-2\pi^2 t)$. At $t=1/64$, refining from 16 to 128 intervals per axis reduces the maximum error from **3.64805 × 10⁻⁴** to **5.68705 × 10⁻⁶**. The last observed order is **2.00016** with Δt = h²/8. Forward Euler remains first order in time.

[Convergence CSV](evidence/convergence.csv) · [Analytical comparison](docs/gallery/README.md#verification) · [Material interface and energy checks](docs/material-parallel.md)

## Parallel computing

Add `openmpi-bin libopenmpi-dev`. Use an ordinary user with at least two MPI slots. The last command runs two ranks with two threads each.

```bash
cmake -S . -B build-par -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DCMAKE_CXX_FLAGS=-ffp-contract=off
cmake --build build-par -j 4
python3 -B scripts/examples.py --build build-par --parallel
mpirun --bind-to none -n 2 build-par/heat2d_hybrid --threads 2 verify
```

MPI partitions the plate into row slabs and exchanges neighboring temperatures before each stencil update. In hybrid mode the primary thread makes MPI calls. See the [partition diagram](docs/gallery/decomposition.png) and [hybrid design](docs/hybrid.md).

## Performance highlights

One Ryzen 9 8945HX host, WSL2 Ubuntu 24.04, GCC 13.3 (`-O3 -ffp-contract=off`), Open MPI 4.1.6. **1,024² interior nodes, 192 steps**. Median advance time in milliseconds over five trials after warmup, with the same eight physical cores available to the parallel layouts. Both execution orders use the serial run in that batch as their reference.

| Backend | Ranks × threads | Forward order | Reverse order |
|---|---:|---:|---:|
| Serial | 1 × 1 | 309.30 | 308.08 |
| OpenMP | 1 × 8 | 44.47 | 40.16 |
| MPI | 8 × 1 | 42.94 | 45.25 |
| Hybrid | 2 × 4 | 48.24 | 50.25 |
| Hybrid | 4 × 2 | 53.93 | 70.55 |

Among these layouts, the fastest changed with run order. The 4 × 2 hybrid layout trailed pure OpenMP in both batches. [Raw samples](evidence/hybrid/raw.csv) · [Environment](evidence/hybrid/environment.txt) · [All layouts](docs/hybrid.md) · [Strong scaling](docs/gallery/scaling.png)

## Software architecture

[Grid and field types](include/heat2d/) → [serial update](src/solver.cpp) → [OpenMP](src/openmp.cpp) or [MPI partitions](src/mpi_domain.hpp). The [material kernel](src/material.cpp) is shared across explicit backends. [Tests](tests/) verify numerical results independently of [benchmark drivers](tools/). [Architecture diagram](docs/gallery/architecture.png)

## Reproducibility and documentation

- [Build profiles and test counts](docs/ci.md) cover GCC, Clang, sanitizers and the separate full parallel suite. See [GitHub Actions runs](https://github.com/101225-wyq/heat2d-hpc/actions/workflows/ci.yml) for the commit and test profile checked.
- [Evidence inventory](docs/evidence.md) explains how to replay or archive original measurements. [Cache](docs/cache.md), [SIMD](docs/simd.md) and [Roofline](docs/roofline.md) experiments include hardware assumptions.
- [Complete technical guide in Chinese](docs/guide.zh-CN.md) preserves the experiment commands. [Two-page technical report](output/pdf/Heat2D.pdf) covers the original solver. Development has used AI assistance.

## Roadmap

[See the roadmap](ROADMAP.md) for open checks and planned multi-node studies. Running Heat2D on a different Linux host? [Share one example result](https://github.com/101225-wyq/heat2d-hpc/issues/new?template=reproduction.md) with your toolchain and measured error.

## Contributing

See [contribution guidelines](CONTRIBUTING.md) and [security reporting](SECURITY.md). Small synthetic reproductions and independent numerical checks are especially useful.

## Citation

Cite **101225-wyq** using [CITATION.cff](CITATION.cff). Record the Git revision, input and build options for your results.

## License

Copyright © 2026 101225-wyq. Heat2D is available under the [MIT License](LICENSE). Third-party dependencies and fonts embedded in the technical report retain their own terms.
