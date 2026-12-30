# Reusing a distributed heat operator

Use this path for a fixed grid, time step, material field and boundary conditions. Each rank holds its own compact coefficients. Temperatures, the number of steps and the destination slab may change. The existing `wall-reuse` policy still accepts mutable inputs. Its comparisons are useful when values can change in place.

## Lifetime and safety

Start with a distributed [MixedSlab](../include/heat2d/mixed_mpi.hpp) on `MPI_COMM_WORLD`. The temperature field and the nodal material map are supplied only by rank zero. Each rank supplies the same grid, boundary conditions and time step.

```cpp
slab.scatter(rank ? nullptr : &initial);
const auto op = slab.prepare_material(dt, grid, rank ? nullptr : &map, bc);
for (int segment = 0; segment < 16; ++segment)
    slab.advance_material(3, op);
slab.gather(rank ? nullptr : &result);
```

[Assembly](../src/material_mpi.cpp) validates input and stability, distributes nodal properties and exchanges interface conductivities. It publishes only after all ranks succeed. A copy shares read-only local coefficients. Destroying the source slab or changing input storage cannot alter the operator. To change coordinates, step size, material, source or wall parameters, assemble a new operator. A fresh application needs an initialized slab with the same dimensions and partitioning.

A collective construction gets a unique rank-zero sequence number. Ranks compare both halves of it, the step count and slab metadata before projecting fixed temperatures. Independent equal-valued constructions cannot be mixed across ranks. All ranks must still enter the same sequence of collective operations. The identifier is local to the MPI job. The ordinary halo exchange, overflow reduction and buffer swap still run every step. Both paths share the same arithmetic. With a fresh slab, the new path also avoids retaining a 24 MiB comparison copy on rank zero at 1024². It does not evict a cache created earlier by a different policy.

## Paired results on one machine

[Recorded environment](../evidence/material-operator/environment.txt) · [timings](../evidence/material-operator/samples.csv) · [per-call records](../evidence/material-operator/calls.csv.gz) · [summary](../evidence/material-operator/summary.csv)

WSL2, Ryzen 9 8945HX, GCC 13.3 Release `-O3 -ffp-contract=off`, Open MPI 4.1.6. Four single-threaded ranks rotate over CPUs 8, 10, 12 and 14. The [two material maps, DRNR boundaries and stability margin](material-wall.md) are held fixed within each pair. Horizontal interfaces align with a partition boundary. Vertical interfaces cross the partitions. A block runs all four arms in independent MPI jobs with balanced order. Each of 12 blocks covers six inputs. Every job has a four-step warmup on separate state. The 288 formal trials and 288 separate diagnostics check both time layers against serial.

Median / P90 milliseconds for 48 steps, each P90 is observation 11 of 12 in ascending order. The timer includes temperature scatter/gather, initial assembly, all advances and release. It excludes process launch, slab creation, reference generation and validation. The baseline uses `wall-reuse` throughout, including arms called `four-reuse` and `sixteen-reuse` within this study.

| Nodes | Interface | 4 × 12 baseline | 4 × 12 operator | 16 × 3 baseline | 16 × 3 operator |
|---|---|---:|---:|---:|---:|
| 64² | Horizontal | 0.822 / 1.125 | 0.764 / 0.859 | 0.893 / 0.972 | 0.748 / 1.009 |
| 64² | Vertical | 0.772 / 2.303 | 0.763 / 1.054 | 0.919 / 1.103 | 0.805 / 0.922 |
| 256² | Horizontal | 8.325 / 11.254 | 7.970 / 10.144 | 10.330 / 13.061 | 8.257 / 9.714 |
| 256² | Vertical | 9.301 / 11.476 | 8.345 / 9.620 | 10.846 / 11.780 | 8.148 / 8.754 |
| 1024² | Horizontal | 195.050 / 210.610 | 170.190 / 184.306 | 213.993 / 231.453 | 162.958 / 199.387 |
| 1024² | Vertical | 196.354 / 223.655 | 168.301 / 193.990 | 213.167 / 230.699 | 163.863 / 186.395 |

At 1024², the old rank-zero array comparison alone costs 1.76–1.84 ms per subsequent call in diagnostic trials. With sixteen calls, the formal mean of the later per-call maxima falls from 6.22 to 3.91 ms horizontally and 6.15 to 3.92 ms vertically, taking the median across blocks. The gain also includes changes to first assembly, snapshot storage and collective agreement. The 64² horizontal P90 rose for sixteen calls. These short samples cannot establish a general tail-latency guarantee.

## Reproduction and checks

Start from the [parallel build](../README.md#parallel-computing). Contracted floating-point operations were disabled for the reference CSVs. Use a fresh directory and a quiet host with four available physical cores. Adjust CPU IDs to the local topology. No network service is required.

```bash
python3 -B scripts/material_operator_report.py
python3 -B tests/material_operator_records.py
python3 -B scripts/material_operator_verify.py --build build-par --out build-par/checks --jobs 2
for f in balance scale interface; do
  cmp "build-par/checks/$f.csv" "evidence/material-operator/$f.csv"
done
out=build-par/operator-$(date +%s)
python3 -B scripts/material_operator_run.py --build build-par --out "$out" --cpus 8 10 12 14
cp build-par/checks/{balance,scale,interface}.csv "$out/"
python3 -B scripts/material_operator_report.py --data "$out" --write
```

The MPI CLI accepts `operator` after the four walls for a single solve. Only the C++ API and segmented benchmark keep the operator across calls. The [test driver](../tests/material_parallel.cpp) exercises copies, source destruction, invalid replacements, re-scatter, mixed identities, overflows and restart. Two policies × five process counts × 1,426 regular checks yielded zero difference in both layers. Additional operator checks compare ten pairs per rank count. The [small problems](../evidence/material-operator/balance.csv) and [scale sweep](../evidence/material-operator/scale.csv) reconstruct energy changes for 6,576 steps. Global residuals stayed below 6 × 10⁻¹⁵ per step and 1.03 × 10⁻¹³ cumulatively. All 36 [interface cases](../evidence/material-operator/interface.csv) matched serial and OpenMP CSVs. The [diagnostic plot](../evidence/material-operator/performance.png) uses the existing Chinese plotting environment and can be regenerated with `scripts/material_operator_plot.py --data evidence/material-operator --out build-par/operator.png` via Python.
