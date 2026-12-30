# Three worked examples

See [first installation](install.md) for prerequisites and the difference between v0.1.0 and current main. Start in the repository root on a Linux machine. The first two examples need CMake 3.22+, Ninja, a C++17 compiler and Python 3.10+ with its standard library. The third adds OpenMP, MPI and two available CPU slots on a single host. On Ubuntu 24.04 the corresponding packages are `g++`, `cmake`, `ninja-build`, `python3`, `libopenmpi-dev` and `openmpi-bin`. GCC includes OpenMP support.

| What to check | Run | Success criterion |
|---|---|---|
| [Pulse](#1-a-single-hot-node) | One Euler step | All 25 nodes agree with hand calculations |
| [Composite plate](#2-two-materials-and-an-internal-heat-source) | 100 steps | All 18 nodes agree with a rational 1D reference within $10^{-12}$ |
| [Parallel timing](#3-one-grid-three-execution-modes) | 64 steps per trial | Each field agrees with serial within $10^{-12}$ |

For a quick check, build the first two executables and run [the example checker](../scripts/examples.py). It exits with a nonzero status on failure. Continue to [example 3](#3-one-grid-three-execution-modes) for the parallel build.

```bash
cmake -S . -B build-serial -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build-serial -j 2 --target heat2d_solve heat2d_material
python3 -B scripts/examples.py --build build-serial
```

These commands build a subset of targets. Before running CTest or installing, complete the build with `cmake --build build-serial -j 2`.

## 1. A single hot node

A unit square starts at zero temperature except for a unit pulse at its center. All edges remain at zero. Solve $\partial_t T=\alpha\nabla^2 T$ with $\alpha=1$, four intervals per axis, spacing $h=1/4$ and $\Delta t=1/128$.

```bash
build-serial/heat2d_solve pulse 4 1 0.0078125 > build-serial/pulse.csv
cat build-serial/pulse.csv
```

Forward Euler with a five-point stencil assigns each neighbor weight $r=\alpha\Delta t/h^2=1/8$. The center keeps $1-4r=1/2$. After one step the exact discrete answer is

```text
0   0       0       0       0
0   0       0.125   0       0
0   0.125   0.5     0.125   0
0   0       0.125   0       0
0   0       0       0       0
```

![The initial pulse and the one-step solution](gallery/pulse.png)

The checker computes each expected value by its distance from the pulse. The [reference CSV](../evidence/pulse.csv) lists all points in increasing `i` within each `j` row. This short test can catch accidental in-place updates.

**If the result differs** — `4` counts intervals, so there are five nodes per side. For this input, $\Delta t \le h^2/4 = 0.015625$ is required. The checker also confirms that `0.02` triggers the solver's stability diagnostic.

## 2. Two materials and an internal heat source

A unit square of unit thickness contains two materials in ideal contact at $x=0.5$. Heat enters at the left edge held at 100 and leaves through the right edge held at 20. The top and bottom are insulated. The initial temperature is 20 before applying the wall values. The governing equation is

$$
C\,\partial_t T=\nabla\cdot(k\nabla T)+Q .
$$

The [input CSV](../examples/two_layer.csv) supplies six x coordinates spaced by 0.2 m and three y coordinates at 0, 0.35 and 1 m.

| Region | Conductivity $k$ (W/m/K) | Volumetric heat capacity $C$ (J/m³/K) | Source $Q$ (W/m³) |
|---|---:|---:|---:|
| $x < 0.5$ | 1 | 4 | 32 |
| $x > 0.5$ | 4 | 1 | 8 |

Use the serial build above. Boundary arguments are ordered left, right, bottom, top. `D` sets temperature and `N` sets the outward temperature gradient. First query the stable step limit, then evolve for 100 steps of 0.002 s to $t=0.2$ s.

```bash
build-serial/heat2d_material limit examples/two_layer.csv D:100 D:20 N:0 N:0
build-serial/heat2d_material solve examples/two_layer.csv 100 0.002 D:100 D:20 N:0 N:0 > build-serial/step100.csv
head -n 7 build-serial/step100.csv
```

Expect a limit of approximately **0.00376923076923 s**. Temperatures on each of the three rows, rounded to six decimals, should match this profile.

| $x$ (m) | 0 | 0.2 | 0.4 | 0.6 | 0.8 | 1 |
|---|---:|---:|---:|---:|---:|---:|
| $T$ | 100 | 62.628447 | 36.789429 | 27.115111 | 23.509618 | 20 |

![Two-layer plate with a change in conductivity at x = 0.5](gallery/two-layer.png)

**Independent check** — The problem is uniform along y. The checker solves a one-dimensional thermal circuit with exact fractions. Each link has resistance per unit area $R_{i+1/2}=(\Delta x/2)(1/k_i+1/k_{i+1})$. The interface resistance is 0.125 m² K/W. Using the old temperatures, define $q_{i+1/2}=(T_i-T_{i+1})/R_{i+1/2}$. Update each free node by

$$
T_i^{n+1}=T_i^n+\frac{\Delta t}{C_i}
\left(\frac{q_{i-1/2}-q_{i+1/2}}{\Delta x}+Q_i\right).
$$

The checker compares the full-precision reference with every output point and checks the coordinates and properties. The rounded table is for visual inspection. See [the material discretization](material.md) and [ParaView export](paraview.md) for further experiments.

**If the solver rejects the file** — Preserve the exact header, zero-based indices and increasing x within each row. A CSV redirection to the input path will truncate the source. Always use a different filename for the output. After changing a material or spacing, query `limit` again.

Continue with [time refinement and the heat budget](research-case.md) to estimate the effect of the time step and wall temperature.

## 3. One grid, three execution modes

Compare a single serial worker with two OpenMP threads and two MPI ranks. This is a small timing exercise suitable for a two-slot host. Use a separate build directory to enable both backends.

```bash
cmake -S . -B build-par -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DHEAT2D_OPENMP=ON -DHEAT2D_MPI=ON -DCMAKE_CXX_FLAGS=-ffp-contract=off
cmake --build build-par -j 2 --target heat2d_solve heat2d_material heat2d_bench heat2d_mpi
python3 -B scripts/examples.py --build build-par --parallel
```

The checker repeats the first two examples, then measures three implementations of the equation from example 1. The unit square has zero-temperature walls and a smooth asymmetric initial field

$$
T(x,y,0)=(1+x+0.5y)\sin(\pi x)\sin(\pi y).
$$

Here the first two sizes count **interior nodes**. With $256\times192$ interior nodes, $\Delta x=1/257$, $\Delta y=1/193$ and $\Delta t=0.25/(\Delta x^{-2}+\Delta y^{-2})$. Each run advances 64 steps. The [shared problem definition](../include/heat2d/experiment.hpp) fixes these parameters across backends.

To inspect the raw trials, run the three commands separately.

```bash
build-par/heat2d_bench serial 256 192 64 5
OMP_NUM_THREADS=2 OMP_DYNAMIC=false build-par/heat2d_bench omp 256 192 64 5
OMP_NUM_THREADS=1 mpiexec -n 2 build-par/heat2d_mpi --require-ranks 2 256 192 64 5
```

On current main, `--require-ranks 2` checks the actual size of `MPI_COMM_WORLD` before the timed run. The Python checker passes it automatically. The older v0.1.0 binary lacks this option. Use the [tag-specific procedure](install.md#reproduce-v010) for that release.

Each executable warms up once and prints five rows of `repeat,seconds,max_abs_diff`. The serial and OpenMP timers cover the advance only. The MPI timer includes the halo exchanges and uses the slowest rank's elapsed time. Initialization, distribution, final gathering and validation are outside the timers. Every measured output is compared with a serial field. Check that all 15 times are positive and finite and every maximum absolute difference is at most $10^{-12}$.

The checker prints the median and $S=T_{\mathrm{serial}}/T_{\mathrm{backend}}$. Speed below 1× is possible on a small grid because synchronization and communication can dominate. These short runs use the host's default placement and have no speed requirement.

![Separate eight-core performance study with two grid sizes and reversed execution order](gallery/parallel.png)

The figure shows a **separate eight-core study** of larger problems on one machine. The [study protocol](hybrid.md) records its grid sizes, CPU binding, variants and repetitions. Use it for a controlled scaling study.

**If MPI cannot start** — Check that `mpiexec` comes from the MPI installation detected by CMake. Use `--mpiexec /path/to/mpiexec` with the checker if needed. Run as an ordinary user with two available MPI slots. If the OpenMP team size differs, check `OMP_THREAD_LIMIT` and the process CPU allocation.
