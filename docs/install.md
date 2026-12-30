# First installation on Linux

[English quick start](../README.md#quick-start) · [中文快速开始](../README.zh-CN.md#快速开始) · [Time refinement and heat balance](research-case.md)

Choose a source revision before running commands. **v0.1.0** supports in-tree examples and out-of-source builds. **Current main** adds installation into a user directory, a rank-count check and the time-refinement study. Do not mix scripts and binaries from different revisions.

## 1. Install the tools

On Ubuntu 24.04, run the package commands with administrator privileges. Use a normal user for everything else, including MPI. A minimal container may lack `sudo`. In that case run just the package commands as root, omitting `sudo`, then switch to a regular account.

```bash
sudo apt-get update
sudo apt-get install -y --no-install-recommends g++ cmake ninja-build python3 ca-certificates curl
```

The build uses CMake 3.22+, a C++17 compiler and Ninja. The examples use the Python 3.10+ standard library. The binary itself needs no Python. HTTPS downloads require curl and a trusted certificate store. If the source is already available locally, omit the download tools. MPI is optional. The Ubuntu package sources must include `universe` for the parallel tools.

## 2. Pick one source

### Reproduce v0.1.0

Start in a new, empty directory. The attached manifest checks the extracted files. Stop on any download or checksum error. The manifest and archive come from the same release, so this checks consistency without establishing an independent signature.

```bash
set -e
repo=https://github.com/101225-wyq/heat2d-hpc
curl -fLsS --retry 3 "$repo/archive/refs/tags/v0.1.0.tar.gz" -o v0.1.0.tar.gz
curl -fLsS --retry 3 "$repo/releases/download/v0.1.0/heat2d-hpc-0.1.0-files.sha256" -o heat2d-hpc-0.1.0-files.sha256
tar -xzf v0.1.0.tar.gz
cd heat2d-hpc-0.1.0
sha256sum -c --quiet --strict ../heat2d-hpc-0.1.0-files.sha256
```

Success is silent. The manifest covers 2,481 files. Follow the [release quick start](https://github.com/101225-wyq/heat2d-hpc/blob/v0.1.0/README.md#quick-start) and [release examples](https://github.com/101225-wyq/heat2d-hpc/blob/v0.1.0/docs/examples.md). The `v0.1.0` checker requests two ranks without verifying the actual MPI world size. Check `mpiexec -n 2 build-par/heat2d_mpi` separately. Both output rows must start with `ranks=2`. Skip the install and research commands below on this tag.

### Work with the latest development version

Install Git with `sudo apt-get install -y --no-install-recommends git`. Use a new directory. Record the revision with the results. A collaborator can replay it with `git switch --detach` and the recorded commit ID.

```bash
git clone https://github.com/101225-wyq/heat2d-hpc.git
cd heat2d-hpc
git rev-parse HEAD
```

## 3. Build and verify

Run the [serial quick start](../README.md#quick-start). The build should register **85** tests when Python is required. For a lighter first run the [worked examples](examples.md) build only selected targets. A partial build cannot run all tests or install all executables. Complete the build before continuing.

For parallel work, install the runtime and development headers, then follow the [parallel build](../README.md#parallel-computing) in its own directory.

```bash
sudo apt-get install -y --no-install-recommends openmpi-bin libopenmpi-dev
```

## 4. Install under your own account

On current main, run from the source root after a complete build. Choose an unused prefix. Reinstalling into an existing prefix can replace its files.

```bash
prefix="$HOME/heat2d-serial"
cmake --install build-serial --prefix "$prefix"
"$prefix/bin/heat2d_solve" verify
"$prefix/bin/heat2d_material" limit "$prefix/share/heat2d/two_layer.csv" D:100 D:20 N:0 N:0
python3 -B tests/install_cli.py --build build-serial
```

Expect a final order near **2.00016** and a stable time-step limit of **0.00376923076923 s**. The last command installs into a temporary directory, moves it, runs outside the source tree and compares 16,641 temperatures with the discrete sine mode and the analytical solution. The test removes only its own temporary directory.

The prefix contains the solver programs, a two-layer input, the license and citation. Shared builds also put internal libraries under `lib/heat2d` on Linux. Keep the source for Python scripts, documentation and data. Use a separate prefix for `build-par` and run `python3 -B tests/install_cli.py --build build-par --parallel`. MPI and system runtime libraries must be available on the execution host.

## Troubleshooting

| Symptom | First check |
|---|---|
| Package download times out | Verify DNS, HTTPS and mirror access before configuring CMake. Preserve signature checks. Offline users can transfer verified packages for the same OS and architecture. |
| CMake cannot find Ninja, the compiler or Python | Check `ninja --version`, `g++ --version` and `python3 --version`. Use a fresh build directory after changing the toolchain. |
| Only 70 serial tests | Install Python, then configure with `-DHEAT2D_REQUIRE_PYTHON_TESTS=ON`. Test registration alone does not prove execution. |
| Missing binaries or incomplete install | Check `--build` and build **all** targets. Check the source version if installation succeeds but no programs appear. |
| MPI headers, executable or slots missing | Install both MPI packages. Check `mpiexec --version` and the CMake cache. Use two available slots. Run as a regular user. |
| MPI rank count or OpenMP team mismatch | Check the launcher's `-n` support, MPI library and `OMP_THREAD_LIMIT`. Rebuild after updating sources. Discard timings from mismatched runs. |
| No terminal output from `verify DIR` | Inspect `DIR/convergence.csv` and `DIR/field.csv`. Use a new directory to preserve earlier data. Omit `DIR` to print the table. |

For a [reproduction report](../.github/ISSUE_TEMPLATE/reproduction.md), include the revision, OS, compiler, CMake, build flags, launch commands, test counts and maximum errors. Use synthetic data. The [CI profiles](ci.md) explain the difference between a smoke run and a full regression.
