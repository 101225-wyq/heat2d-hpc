# Continuous verification

[Workflow](../.github/workflows/ci.yml) · [Local driver](../scripts/ci.py) · [Worked examples](examples.md)

Use [GitHub Actions](https://github.com/101225-wyq/heat2d-hpc/actions/workflows/ci.yml) to check the exact commit and trigger. Select a manual run for the full parallel suite. Hosted timings are for test diagnostics only.

## Profiles

The Linux jobs use CMake 3.22 or later, Ninja, C++17 and Python 3.12 on Ubuntu 24.04. Each build has its own directory. SIMD experiments and hardware counters are opt-in outside this matrix.

| Profile | Toolchain | Registered | Selected | Trigger |
| --- | --- | ---: | ---: | --- |
| `serial` | GCC, Clang in separate jobs | 85 each | 85 each | Pull requests, updates to main, manual dispatch |
| `sanitize` | GCC with ASan and UBSan | 85 | 85 | Same |
| `parallel` | GCC, OpenMP, Open MPI | 359 | 20 | Pull requests, updates to main |
| `full` | GCC, OpenMP, Open MPI | 359 | 359 | Manual dispatch replaces the parallel smoke run |

The smoke list in the driver exercises serial verification, PCG heat balance, the three parallel backends, mixed boundaries, material interfaces, operator reuse, error paths and an archived data replay. Full regression also runs the reference solvers, additional MPI process and thread combinations, timing harness checks and historical evidence replays. The GCC serial job checks document links, numerical examples and VTK export. The parallel job executes a small example with no speed threshold. Long benchmark campaigns need a controlled machine and stay outside CI.

## Clean installation and example checks

The `Ubuntu minimal / first install` job starts in a fresh `ubuntu:24.04` container. It installs serial prerequisites, builds a source copy without Git history as a regular user, verifies the installed programs, then adds Open MPI and runs all three worked examples. The image tag tracks Ubuntu updates. This is a maintainer check and leaves the independent reproduction request open.

The regular GCC jobs run [installation and relocation checks](../tests/install_cli.py), [thermal reference tests](../tests/research_case.py) and [launcher failure cases](../tests/example_checks.py) outside CTest. The CTest counts above are unchanged. These checks exercise synthetic inputs and intentionally wrong launches, including an MPI launcher that silently starts one process.

## Technical guide

The [Pages workflow](../.github/workflows/pages.yml) builds the serial CLI programs, reruns the [cooling case](cooling-plate.md) and [composite study](research-case.md), and checks the [continuous reference](plate-series.md). Its Python tests run separately from CTest. Pull requests validate the build. Only main in the upstream repository can upload and deploy the eight generated files.

To preview a committed revision, use a Git checkout, install NumPy for the extra Fourier check and run the following from the repository root with a fresh build directory. The two default studies, report and renderer use the standard library. The preview links to the current Git commit, so uncommitted changes will only appear locally.

```bash
cmake -S . -B build-guide -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF
cmake --build build-guide --target heat2d_material heat2d_solve -j 2
python3 -B scripts/check_docs.py --build build-guide
python3 -B tests/cooling_plate.py --build build-guide
python3 -B tests/reproduce.py --build build-guide
python3 -B scripts/reproduce.py --build build-guide --output build-guide/run
OPENBLAS_NUM_THREADS=1 python3 -B scripts/plate_series.py --case build-guide/run/cooling
python3 -B tests/site.py --case build-guide/run/cooling
python3 -B scripts/build_site.py --case build-guide/run/cooling --output build-guide/site --revision "$(git rev-parse HEAD)"
python3 -m http.server 8000 --bind 127.0.0.1 --directory build-guide/site
```

Open `http://127.0.0.1:8000/` and compare both fields. The [generator](../scripts/build_site.py) selects three numeric CSVs, three HTML pages, one stylesheet and a [small source package](../scripts/study_source.py). Git supplies committed sources from an explicit list. The package contains its revision and license. CI unpacks the archive, recompiles the material solver and requires byte-identical CSVs on that runner. It checks coordinate order, energy, trends, reference tolerances, source links and fragments. The local report, build tree and logs stay outside the artifact. Follow the [GitHub custom workflow guide](https://docs.github.com/en/pages/getting-started-with-github-pages/using-custom-workflows-with-github-pages) to configure a deployment. The upstream workflow limits deployment permissions to the dedicated job.

## Run locally

Install `cmake`, `ninja-build`, `g++`, `clang` and `python3` from the Ubuntu package manager. Add `openmpi-bin` and `libopenmpi-dev` for the two parallel profiles. Run these commands from the repository root as a regular user.

```bash
CXX=g++ python3 -B scripts/ci.py serial --build build-gcc
CXX=clang++ python3 -B scripts/ci.py serial --build build-clang
CXX=g++ python3 -B scripts/ci.py sanitize --build build-san
CXX=g++ python3 -B scripts/ci.py parallel --build build-parallel
python3 -B scripts/check_docs.py --build build-gcc
python3 -B scripts/examples.py --build build-gcc
python3 -B tests/vtk_export.py --build build-gcc
python3 -B scripts/examples.py --build build-parallel --parallel
python3 -B tests/install_cli.py --build build-gcc
python3 -B tests/install_cli.py --build build-parallel --parallel
python3 -B tests/example_checks.py --build build-parallel
python3 -B tests/research_case.py
python3 -B scripts/research_case.py --build build-gcc
python3 -B scripts/research_case.py --build build-gcc --hot 60
```

To exercise the entire parallel configuration on the same source snapshot, use `python3 -B scripts/ci.py full --build build-parallel --test-only`. After changing the source, remove `--test-only` from the command to rebuild. The default is two jobs. Choose `--jobs` according to available resources and leave the machine idle during the MPI reference test.

- The driver prints commands and checks the CTest JSON inventory for unique names, disabled tests, missing binaries and the expected count. CTest must run at least one test. The driver compares the requested names to the actual JUnit XML in `<build>/ctest-<profile>.xml` and rejects skips, failures or duplicate entries. Review the counts and smoke names in the driver alongside intentional changes to test registration.
- Sanitizers run with debug symbols, frame pointers, leak checks and abort-on-error. This matters for invalid-input tests that expect a nonzero return. A sanitizer diagnostic is a test failure even for a rejection case.
- The parallel profiles let Open MPI oversubscribe slots on small machines and request passive OpenMP waiting. This arrangement checks correctness. For performance results, use the per-experiment affinity settings, physical core counts and idle checks.
- The workflow uses read-only repository access and disables checkout credential persistence. It has no publishing step.

## Check for missing dependencies

With `BUILD_TESTING=ON`, the serial configuration can run 70 C++ tests without Python. CMake now warns when the 15 Python tests are omitted. Single-backend configurations may also omit that backend’s Python CLI test. Use `-DHEAT2D_REQUIRE_PYTHON_TESTS=ON` to make such an omission a configuration error. The CI driver sets this option and pins CMake to the interpreter running the driver. The serial suite requests Python 3.9 or later. The combined suite needs at least 3.10 for `itertools.pairwise` and strict `zip`, plus both the MPI launcher and `mpirun` on PATH. Enabling the optional SIMD suite also requires Python for tests.

```bash
cmake -S . -B build-no-python -G Ninja -DCMAKE_DISABLE_FIND_PACKAGE_Python3=TRUE
ctest --test-dir build-no-python --show-only=json-v1
```

In a different directory, combining the disable flag with `-DHEAT2D_REQUIRE_PYTHON_TESTS=ON` should fail. Use `-DBUILD_TESTING=OFF` to request an executable-only configuration intentionally. Plotting, extra science studies and archived benchmarks have their own dependencies.

## Diagnose timeouts

The [hybrid reference test](../tests/cli.py) launches 155 MPI jobs with three processes and two OpenMP threads per process. It checks six inputs against 17 schedules, three more inputs against nine adaptive schedules, nine invalid configuration or team-size cases and 17 unstable-step rejections. All launches share the 240-second CTest timeout. MPI startup and teardown occur for each call, including expected failures.

Two prior 22-job CTest runs exceeded 240 seconds. Their isolated retries took [177.66 seconds](../evidence/material-reduce/validation.log) and [147.08 seconds](../evidence/material-wall/validation.log). The observations are consistent with resource contention. They do not identify a unique cause. CTest now schedules `hybrid_reference` with `RUN_SERIAL` so it runs alone within that CTest invocation. External workloads can still interfere. The timeout, reference cases and numerical thresholds are unchanged.

If a run fails, keep its log. Check `Testing/Temporary/LastTest.log`, confirm MPI slots and the available OpenMP team size, and rerun `ctest --test-dir build-parallel -j1 -R '^hybrid_reference$' --no-tests=error --output-on-failure`. Report both attempts. A small runner can pass the smoke set and still lack enough resources for full regression.

## Mixed-wall test coverage

The initial 344-test build ran 32 exchange configurations in one test for each team shape. The 1 × 8 test timed out while working through that list. The new inventory replaces five tests with 20. Each shape runs four disjoint groups, selecting indices modulo four. All 160 shape/configuration pairs remain covered. Each group retains the existing 90-second timeout. The executable without arguments still runs the full list. The CI driver verifies all group arguments when it reads the CTest inventory.
