# Heat2D figure gallery

[Rebuild locally](#rebuild-locally) · [Transient solution](#transient-solution) · [Verification](#verification) · [Worked examples](#worked-examples) · [Parallel performance](#parallel-performance) · [Implementation](#implementation)

## Rebuild locally

Run from the repository root. The gallery needs only two serial executables plus Python with NumPy, Matplotlib and Pillow. It uses a noninteractive backend and the DejaVu fonts shipped with Matplotlib. MPI launchers, vector extensions and access to hardware counters are unnecessary for **replaying** these figures.

```bash
cmake -S . -B build-gallery -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS=-ffp-contract=off
cmake --build build-gallery -j 2 --target heat2d_solve heat2d_material
python3 -B scripts/gallery.py --build build-gallery --out build-gallery/figures
```

On Ubuntu 24.04 the graphics dependencies are `python3-numpy`, `python3-matplotlib` and `python3-pil`. The archived figures were generated with Python 3.12, NumPy 1.26.4, Matplotlib 3.6.3 and Pillow 10.2.0. The [entry point](../../scripts/gallery.py) writes ten PNGs and one animated GIF. Use an independent output directory to compare your figures against the ones here. Font and plotting library versions can change pixels. Numerical checks run before plotting. The timing panels replay **archived measurements**. The commands above do not run new benchmarks.

## Transient solution

![A 65 by 65 plate with two hot spots diffusing over 400 steps and the temperature profile through the midline](evolution.gif)

Two Gaussian hot spots diffuse in a unit square with fixed zero temperature on all four sides. In this dimensionless example $k=C=1$ and $Q=0$. The initial field is the sum of two Gaussians $A\exp[-((x-a)^2+(y-b)^2)/(2\sigma^2)]$. The parameter sets $(a,b,A,\sigma)$ are $(0.295,0.47,1,0.067)$ and $(0.71,0.53,0.74,0.10)$. After imposing the walls, divide by the largest nodal value.

[The case generator](../../scripts/gallery_cases.py) sends the resulting 65 × 65 field to [the C++ material solver](../../src/material_cli.cpp) with $\Delta t=1/32768$. Each frame starts from the same input and advances 0, 10, …, 400 steps. All 41 frames are checked against a separate NumPy update, using a center weight of 1/2 and four neighbor weights of 1/8. Each full field must agree within $10^{-12}$. The GIF holds the first and last frames for readability. Color limits and profile axes stay fixed.

![A contour map and a matching three-dimensional surface of the computed temperatures at step 60](temperature.png)

Both views show step 60. The vertical coordinate on the right is temperature. The physics is two-dimensional. The contour interval is 0.1 starting at 0.05. Shading between nodes aids visualization.

## Verification

![Computed and analytic profiles of the sine mode and the absolute centerline error](analytic.png)

[The verification routine](../../src/verify.hpp) solves the unit-diffusivity equation with initial field $\sin(\pi x)\sin(\pi y)$ and homogeneous Dirichlet boundaries. At $t=1/64$ the analytic amplitude is $\exp(-2\pi^2t)$. The profile markers sample every eighth node. The error plot uses every centerline node. The gallery independently evaluates the exact field with NumPy and checks the maximum over all 129 × 129 nodes.

![Four-grid maximum error and observed convergence orders with an h squared reference guide](convergence.png)

The dashed guide has slope −2 versus the number of intervals $N$. The script checks new C++ values against the [archived four-level verification](../../evidence/convergence.csv) to absolute tolerance $10^{-12}$. The measured order uses $\log_2(E_N/E_{2N})$ and must be in [1.9, 2.1]. Because $\Delta t=h^2/8$, the experiment combines spatial and temporal refinement.

## Worked examples

![A hand-checkable initial pulse and the 25 nodal values after one update](pulse.png)

The [pulse example](../examples.md) uses [the uniform solver](../../src/solve.cpp). Its first step is compared to an explicit 5 × 5 reference array and the [recorded nodal values](../../evidence/pulse.csv). The axes show array indices. Total nodal temperature need not stay constant later because the boundaries are held at zero.

![Four temperature profiles in a two-material slab with a discontinuity in conductivity](two-layer.png)

For the [two-layer input](../../examples/two_layer.csv), the left edge is at 100, the right edge at 20, and the horizontal edges are insulated. The three computed rows agree to within $10^{-12}$. The figure shows one row after 1, 10, 50 and 100 steps. Lines interpolate between computed nodes for display. The physical interface lies between the third and fourth nodes. See the [worked example](../examples.md) for the independent reference calculation.

## Parallel performance

The main plots below come from three separate experiments on **one** Ryzen 9 8945HX under WSL2, GCC 13.3, Release `-O3 -DNDEBUG`, double precision and no fused multiply-add contraction in the vectorized kernels. Parallel cases use Open MPI 4.1.6 and GCC OpenMP. [The plotting code](../../scripts/gallery_performance.py) reads raw measurements and recomputes medians. No speedup combines timings across studies.

The square sizes count **interior points** per axis. [The benchmark initial field](../../include/heat2d/experiment.hpp) is $(1+x+y/2)\sin(\pi x)\sin(\pi y)$. The explicit update uses $r_x+r_y=0.25$ and fixed zero edges. Times cover advancing the field, including required synchronization and communication. Launch, initialization, file output and the full-field correctness check are outside this interval. Each recorded result must agree with its serial reference to at most $10^{-12}$.

![Five-run median OpenMP, hybrid and MPI timings in two execution orders with serial reference times](parallel.png)

**Eight-core layouts.** The numbers above each panel are serial medians in forward and reverse order. The chart shows pure OpenMP, two mixed layouts and pure MPI with the same eight cores, using the original row kernel and blocking MPI exchange. Both mixed layouts were slower than OpenMP for these inputs. The [complete records](../../evidence/hybrid/raw.csv) also include the single-rank and single-thread controls of the hybrid backend. See the [environment](../../evidence/hybrid/environment.txt) and [protocol](../hybrid.md).

![Speedup and efficiency for vectorized OpenMP and MPI at 1, 2, 4, 8 and 16 workers for three fixed sizes](scaling.png)

**Strong scaling.** For each column, the serial reference is the same-size `auto256_blocked8` median. The parallel variants are `omp_simd_local` and `mpi_simd`. Five runs per configuration, one thread or rank per selected core. Dashed lines mark 1× speedup and 100% efficiency. The denominator is a distinct serial kernel, so efficiency can exceed 100%. The MPI speedup at 1024² drops from 6.98× at eight ranks to 6.29× at sixteen. See [local timings](../../evidence/unified/local.csv), [per-rank timings](../../evidence/unified/ranks.csv), [processor topology](../../evidence/unified/siblings.json), [environment](../../evidence/unified/environment.txt) and [protocol](../unified.md).

![Single-core speedup of depth-eight blocking and two vectorization methods for three grid sizes](optimization.png)

**Temporal blocking and SIMD.** Six single-core samples per variant. The reference is GCC's default SSE2 sweep at that size. The combined variants process up to eight time levels per block. [Raw timings](../../evidence/simd/confirm/timings.csv), [environment](../../evidence/simd/confirm/environment.txt) and [vectorization notes](../simd.md) describe this run. The footer reports an independent [16-thread OpenMP experiment](../../evidence/cache/confirmation/omp.csv) with 10 trials per variant. The local-pointer version increased median time by 2.74% at 2048² over 300 steps. See [cache study](../cache-results.md).

## Implementation

![Three MPI ranks own three, two and two interior rows with old edge rows copied into neighboring halos](decomposition.png)

[The fixed-wall partition](../../src/mpi_domain.hpp) assigns the remainder to lower rank numbers. Adjacent ranks exchange full rows of old temperatures, including the two side columns. The first and last rows are physical edges. The partition for mixed boundaries instead includes physical boundary rows in the owned set.

![Solver paths for constant properties, multiple materials and implicit stepping with distinct backend support](architecture.png)

The [diagram generator](../../scripts/gallery_diagrams.py) summarizes the [uniform](../../include/heat2d/solver.hpp), [nonuniform hybrid](../../src/nonuniform_hybrid.cpp), [material](../../src/material.cpp) and [implicit](../../src/implicit.cpp) paths. Backend and verification coverage varies by case. In particular, implicit PCG is serial, and multi-material OpenMP and MPI are separate backends.
