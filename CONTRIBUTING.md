# Contributing to Heat2D

Contributions to Heat2D use the [MIT License](LICENSE). Only submit work you have the right to share under these terms. Never attach proprietary meshes, machine credentials or personal paths.

## Reproduce first

Use the [three worked examples](docs/examples.md). For a numerical discrepancy, include the smallest synthetic input, wall order, time step, units, compiler flags, execution mode and the first failing step. Compare both time layers before comparing performance. See [security reporting](SECURITY.md) for sensitive defects.

## Make a focused change

1. Start a short-lived branch from the current development baseline. Keep solver changes and measurement-only changes reviewable separately.
2. Follow nearby C++17 and Python conventions. Preserve serial builds with MPI and OpenMP disabled. Avoid hidden dependencies on a working directory or an existing build.
3. Add an independent reference or a regression case. Explain any change to stability bounds, boundary ownership, floating-point operation order or the physical model. Never relax tolerances to make an optimization pass.
4. Run `python3 -B scripts/ci.py serial --build build-review`. For parallel changes also run `python3 -B scripts/ci.py parallel --build build-check` and the affected full suites. When adding a test, update registration expectations and confirm missing dependencies are diagnosed.
5. Check links and examples with `python3 -B scripts/check_docs.py --build build-review`. Describe your tests, remaining uncertainties, use of generated code and the provenance of imported assets. Include any required attribution and license notices.

## Benchmark reports

Record hardware, OS, compiler, flags, affinity, ranks, threads, grid definition, steps, repetitions and time boundaries. Report the serial reference, raw samples, dispersion and slowdowns. Keep timings outside pass/fail gates. Preserve original evidence and add a new directory for a new campaign. See [evidence handling](docs/evidence.md).
