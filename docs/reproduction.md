# Reproduce the plate studies on another machine

Start with a fresh copy of **current main** or the exact source archive linked from the documentation site. These scripts were added after v0.1.0. Keep the archive's full commit ID with your results. The cases are synthetic and require no external datasets, MPI or Python packages.

[Download just the serial study sources](https://101225-wyq.github.io/heat2d-hpc/reproduce.html) if bandwidth is limited. Follow the SHA-256 check on that page, extract the package and use the commands below with `BUILD_TESTING=OFF`. The full repository is needed for CTest and the complete documentation.

## Build and run

Follow the [Linux installation guide](install.md) for C++17, CMake 3.22+, Ninja and Python 3.10+. Run these commands as a regular user at the source root. Use a fresh build directory so the executable and scripts come from the same revision.

```bash
cmake -S . -B build-study -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF
cmake --build build-study --target heat2d_material -j 2
python3 -B scripts/reproduce.py --build build-study --output build-study/check-01
cat build-study/check-01/report.md
```

If you already built `heat2d_material` from the same source, just run the third command with your build directory. The [runner](../scripts/reproduce.py) accepts a new or empty output directory. Choose `check-02` on a second run. The case drivers run offline. No account or Git installation is required.

## Read the evidence

Look for exit code zero and **PASS for both serial cases** in `report.md`. The report rounds values for display. Review the original tables when comparing runs.

| Output | What to compare | Acceptance |
|---|---|---|
| `composite.csv` | [Composite plate](research-case.md), 100 °C wall, 0.2 s, 100 to 800 steps. The finest run stores about 49.526138 J. | All 18 temperatures against a decimal network at each level, maximum error ≤ 10⁻¹² K and absolute heat residual ≤ 10⁻¹² J. Both time orders in [0.95, 1.05]. |
| `cooling/summary.csv` | [Cooling plate](cooling-plate.md), 160 J input. Raising h from 250 to 2,500 W/(m² K) lowers the peak from about 48.53 to 43.35 °C. | Maximum error against discrete modes ≤ 10⁻⁹ K, peak error against a continuous series < 0.003 K, absolute heat residual ≤ 10⁻⁸ J, joint grid and step refinement order in [1.9, 2.1] and time order in [0.95, 1.05]. |
| `cooling/field.csv` and `cooling/history.csv` | Inspect the final temperature maps and the evolution of peak and mean temperature. | Check the units and cooler response at higher h before interpreting the result. |

The reported temperature errors measure agreement with independent discrete references. The cooling study checks the continuous center temperature separately. Its grid study reduces the time step by four with each halving of mesh spacing. Both drivers verify the fields and budgets before the runner reads their summaries. The runner also rejects missing levels, non-finite metrics and inconsistent heat totals. These checks cover two serial studies. A [full regression](ci.md), a parallel verification and validation against measurements are separate tasks.

## Diagnose a failure

Stop at the first failed command. A failed case returns a nonzero status. If the output was writable, `report.md` records the stage and any earlier successful case. Output setup errors can leave no report. Check `build-study/heat2d_material`, use a new output directory, then run just the relevant case for local diagnostics. The runner suppresses child logs to avoid copying private text into feedback and allows five minutes per driver.

```bash
python3 -B scripts/research_case.py --build build-study
python3 -B scripts/cooling_plate.py --build build-study --output build-study/debug-01
```

Check the compiler and source revision, preserve the original observations and avoid changing tolerances. To exercise the report path itself, run `python3 -B tests/reproduce.py --build build-study`.

## Share results voluntarily

1. Review `report.md` locally. It contains the source revision, selected platform and toolchain fields, rounded measurements and the check status. The small package carries `STUDY_REVISION`. For a full archive with no Git metadata, supply the commit ID yourself where the report says `unknown`. Verify that the build matches the source and describe local changes. The script cannot establish the provenance of an existing binary.
2. For a successful independent run, open [Independent reproduction](https://github.com/101225-wyq/heat2d-hpc/issues/new?template=reproduction.md). Paste the reviewed text, add your distribution, build options and any unexpected steps. If using v0.1.0 or another example, fill in the template manually. A report generated locally or in CI alone cannot establish independent reproduction.
3. Use [Build or reproduction problem](https://github.com/101225-wyq/heat2d-hpc/issues/new?template=build.md) for setup problems or [Numerical discrepancy](https://github.com/101225-wyq/heat2d-hpc/issues/new?template=numerics.md) for a mismatch. Give the smallest synthetic reproduction and first sanitized failure. Avoid duplicate issues by checking [existing reports](https://github.com/101225-wyq/heat2d-hpc/issues) first.

GitHub issues are public. Remove personal paths, hostnames, credentials and confidential data. Do not upload build directories or raw logs. Follow the [private reporting guidance](../SECURITY.md) for security concerns. The script sends nothing. You decide whether to submit.
