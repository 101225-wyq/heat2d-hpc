# Changelog

## Unreleased

- Compare two cooling coefficients on a [20 W aluminum plate](docs/cooling-plate.md) and verify the full field against an optional [continuous Fourier solution](docs/plate-series.md).
- Publish a [technical guide](https://101225-wyq.github.io/heat2d-hpc/) with downloadable fields and a pinned source archive. The [local report](docs/reproduction.md) runs two studies without uploading anything.

- [Install](docs/install.md) the Linux command-line programs under a private prefix. CI checks a fresh Ubuntu container, relocation and the full sine field.
- [Measure heat storage](docs/research-case.md) at two wall temperatures and four time steps using a separate thermal network.
- Check the requested MPI rank count inside the timed application. Report missing targets, launcher and OpenMP team errors before accepting comparison results.

## 0.1.0

Initial release of the verified C++17 solver, examples and single-host experiments.

This repository starts with a snapshot of earlier private development. The entries below summarize the work included in that snapshot. For historical measurements and revision identifiers, see [experiment provenance](docs/evidence.md#snapshot-scope).

- [Uniform grids](docs/unified.md) support C++17 serial, OpenMP and MPI runs, with [hybrid execution](docs/hybrid.md) and two-layer comparisons.
- [Mixed boundary conditions](docs/mixed.md) include Dirichlet, Neumann and Robin walls. [Stretched grids](docs/nonuniform.md) include partition tests and independent heat budgets.
- [Static materials](docs/material.md) include volumetric sources, parallel explicit updates and [immutable MPI operators](docs/material-operator.md) for repeated solves.
- [Implicit integration](docs/implicit.md) combines serial backward Euler and PCG with diagonal, line and block preconditioners.
- [Worked examples](docs/examples.md), a [reproducible gallery](docs/gallery/README.md), [VTK export](docs/paraview.md) and bilingual instructions provide independent checks.
- [Build profiles](docs/ci.md) check test registration and execution. Constant initialization fixes the Clang wall verification modes. Explicitly constructing both axes fixes invalid-input cleanup under AddressSanitizer.
