# Heat2D roadmap

[Run the examples](docs/examples.md) · [Report a reproduction](https://github.com/101225-wyq/heat2d-hpc/issues/new?template=reproduction.md) · [Contribute](CONTRIBUTING.md) · [中文主页](README.zh-CN.md)

## Released

[**v0.1.0**](https://github.com/101225-wyq/heat2d-hpc/releases/tag/v0.1.0) includes serial, OpenMP and MPI examples, mixed boundary conditions, nonuniform grids and [multi-material verification](docs/material-parallel.md). The [release regression](https://github.com/101225-wyq/heat2d-hpc/actions/runs/52671689542) ran all 359 tests in the parallel build. The README badge tracks pushes to `main`, which run a [smaller parallel selection](docs/ci.md). The published [timings](docs/evidence.md) describe the machines and inputs used for those experiments.

## Available on main

The [installation guide](docs/install.md) separates release reproduction from the new install rules. A [two-layer study](docs/research-case.md) now checks heat budgets and temporal refinement. The [clean Ubuntu job](docs/ci.md#clean-installation-and-example-checks) exercises first installation under a regular user account.

The [technical guide](https://101225-wyq.github.io/heat2d-hpc/) compares two cooling rails on a locally heated aluminum plate. Its [verification page](https://101225-wyq.github.io/heat2d-hpc/verification.html) separates discrete agreement, energy closure and convergence. The [source and reproduction instructions](https://101225-wyq.github.io/heat2d-hpc/reproduce.html) travel with the build revision.

## Next checks

The following checks are open. A passing build on the maintainer's machine or on a hosted runner leaves the independent reproduction checks open.

| Check | What would close it |
|---|---|
| Check the 20 W case independently | Use the [pinned source and guide](docs/reproduction.md) on another system. Supply a reviewed report, the exact revision and any difficulties. Record the peak and energy residual for both coefficients. Optionally compare all 1,666 final temperatures with the [continuous solution](docs/plate-series.md). |
| Install on another Linux host | An independent user builds a clean release with the [quick start](README.md#quick-start), records the toolchain and checks all 25 pulse values. The center must be 0.5, the four neighbors 0.125 and all other nodes zero. |
| Reproduce the material interface | Run [the two-layer plate](docs/examples.md#2-two-materials-and-an-internal-heat-source) for 100 steps. Report the maximum absolute error across all 18 nodes against the rational reference. The tolerance is `1e-12`. |
| Compare execution modes | Run [the parallel example](docs/examples.md#3-one-grid-three-execution-modes) with 256 × 192 interior nodes and 64 steps. Check each field against serial within `1e-12` before reporting timings. Include process and thread counts, binding and repetitions. |

A report on **one** example is useful. Include the revision, commands, observed values and any changes needed to run them. Use the [reproduction template](.github/ISSUE_TEMPLATE/reproduction.md) for successful checks and the [issue chooser](https://github.com/101225-wyq/heat2d-hpc/issues/new/choose) for build failures or discrepancies. Follow [security reporting](SECURITY.md) for confidential matters.

## Planned studies

- **Multi-node MPI.** Compare a single host and multiple hosts at fixed problem size. Record rank placement, network, time spent in halo exchange and reductions, raw samples, median and P90. Check the same final field and heat budget on both layouts. Include slowdowns.
- **Documentation usability.** Track which instructions require clarification on an independent system. Reproduce any reported defect, add a regression or revise the guide, then ask whether the updated steps resolve the problem.

## Longer-term work

Hybrid MPI + OpenMP stepping for multiple materials needs interface tests across rank boundaries and a heat balance check. Temperature-dependent properties need a reference problem and a fresh stability analysis. Both are open design questions.

Priorities can change with reproducible reports. Completed items should link to a public test result, reproduction report or release.
