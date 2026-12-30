# Can edge cooling keep a 20 W plate below 45 °C for eight seconds?

A heater runs along the middle of a small aluminum spreader. Two cooling rails contact its long edges. Compare two effective film coefficients while keeping the heater, geometry and coolant temperature fixed.

At 8 s, the simulated center reaches **48.528 °C** with the weaker cooling and **43.346 °C** with the stronger cooling. The mean stays below 45 °C in both runs. Using that mean alone would miss the hot spot. The 45 °C target and all inputs are illustrative. A physical design would require measured contact and cooling data and a model of the attached device.

## Reproduce on Linux

Use the source tree containing this guide. The v0.1.0 archive predates this example. Follow the [installation guide](install.md) for C++17, CMake 3.22+, Ninja and Python 3.10+. The example uses only the Python standard library.

```bash
cmake -S . -B build-plate -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build-plate --target heat2d_material -j 2
python3 -B scripts/cooling_plate.py --build build-plate --output build-plate/results
python3 -B tests/cooling_plate.py --build build-plate
```

The [driver](../scripts/cooling_plate.py) calls the serial C++ [material solver](../src/material_cli.cpp), prints the two summary rows and saves three CSV files. Use a new or empty output directory each time. If a check fails, keep the first diagnostic and the exact source revision for a [reproduction report](reproduction.md).

| Output | What to inspect |
|---|---|
| `history.csv` | Peak and volume-weighted mean at integer seconds from 0 through 8 for each cooling option |
| `field.csv` | Temperature at 8 s for each node, x varying fastest from the lower left. Coordinates in mm. Filter by `h_W_m2K` before reshaping into 17 rows and 49 columns |
| `summary.csv` | One row per film coefficient, with final temperatures, heat balance, maximum discrete reference discrepancy and observed orders |

## Model and engineering assumptions

| Quantity | Assumed value |
|---|---|
| Plate dimensions $L \times H \times b$ | 60 mm along x, 20 mm along y, 3 mm thick |
| Constant conductivity $k$ and volumetric heat capacity $C$ | 160 W/(m K) and 2.4 × 10⁶ J/(m³ K) |
| Initial plate and fixed coolant temperature $T_\infty$ | 25 °C |
| Heater | 20 W over $20 \le x \le 40$ mm, across the full height and thickness |
| Cooling rails | At $y=0,H$, outward heat flux $h(T-T_\infty)$ with $h=250$ or $2500$ W/(m² K) |
| Other faces | Insulated at $x=0,L$ and on both broad faces |

The two-dimensional model assumes no through-thickness temperature gradient. Heat enters as a volumetric source $Q=20/[(L/3)Hb]$ inside the strip and zero outside. At each strip edge, half of the nodal control volume overlaps the heater. Giving those two node columns half the source density keeps the integral at 20 W under refinement. The C++ solver uses SI coordinates and unit depth. Actual thickness enters the source conversion and all extensive energies.

The film coefficient represents an assumed effective path to the coolant. The model omits a separate heater, bond line, contact resistance, radiation and coolant warming. The result covers only the first eight seconds. For example, even the stronger cooling case is still heating at the end of the run.

## Read the results

| $h$ in W/(m² K) | Peak °C | Mean °C | Stored J | Removed J | Signed residual J |
|---:|---:|---:|---:|---:|---:|
| 250 | 48.528031 | 42.771928 | 153.549456 | 6.450544 | −1.58 × 10⁻¹² |
| 2500 | 43.346107 | 37.787461 | 110.483664 | 49.516336 | +2.27 × 10⁻¹³ |

The stronger cooling removes an extra **43.066 J** of the same 160 J input and reduces the hot spot by **5.182 K**. Last digits and residual signs can vary by toolchain. The residual uses unrounded data.

Try a different power without changing the geometry. The heat equation and both film conditions are linear in temperature rise $\theta=T-T_\infty$. At 10 W, halve the rise above 25 °C at every node. In a separate working copy, set `POWER` to `10.0` in the driver, use a fresh output directory and compare with that prediction. The [regression tests](../tests/cooling_plate.py) retain their 20 W expectations.

## Verify the discretization

**Stability.** On this square mesh of spacing $d$, the largest loss rate occurs at a cooled wall. Its half-height control volume doubles the film term. Before every run the driver checks the CLI limit against

$$
\Delta t_{\max} = \frac{C}{4k/d^2+2h/d}.
$$

The chosen step must stay at or below 70% of that limit. The main run uses 49 × 17 nodes, $d=1.25$ mm and 2,048 explicit Euler steps of 0.00390625 s. The tighter of the two limits is about 0.005803 s.

**Full fields.** An independent discrete reference in `mode_history` applies a cosine transform along insulated x with $N$ intervals. Mode $m$ has second-difference eigenvalue $-4\sin^2(m\pi/(2N))/d^2$. The symmetric strip excites only even modes. Each mode evolves as a 1D problem along y with the two film conditions. Reconstruct all 833 temperatures at each of eight one-second checkpoints. The largest absolute difference, `max_error_K`, must stay below or equal to $10^{-9}$ K. This checks the discrete implementation and CSV restarts. It leaves the physical discretization error to the next checks.

**Heat balance.** The zero cosine mode gives the width-averaged temperature rise $\bar\theta$ at each cooled edge. Integrate both outward heat rates from this independent mode at every **old** time level. For nodal volumes $V_i$ with half weights along walls and quarter weights at corners, use

$$
E_{\mathrm{stored}} = C \sum_i V_i\theta_i,\qquad
E_{\mathrm{loss}} = hLb\Delta t \sum_{j=0}^{M-1}
(\bar\theta_0^j+\bar\theta_H^j).
$$

For $M$ steps, require $|E_{\mathrm{stored}}+E_{\mathrm{loss}}-20M\Delta t|\le 10^{-8}$ J. The driver tests each checkpoint and the end of each refinement run. The tests also exercise zero cooling, an incorrect loss sign and a pair of equal and opposite temperature errors that leaves the total energy unchanged.

**Continuous center temperature.** With coordinates measured from the center, the insulated x modes have wave numbers $2\pi m/L$. The symmetric y modes have wave numbers $2z_p/H$, where $z_p \tan z_p=hH/(2k)$ in $(p\pi,p\pi+\pi/2)$. The center rise follows from integrating a constant source against each decaying mode,

$$
\theta_c(t) = \frac{Q}{C} \sum_{m,p\ge0} A_m B_p
\frac{1-\exp(-\lambda_{mp} t)}{\lambda_{mp}},
\qquad
\lambda_{mp}=\frac{k}{C}\left[(2\pi m/L)^2+(2z_p/H)^2\right].
$$

The strip projection gives $A_0=1/3$ and $A_m=2\sin(m\pi/3)/(m\pi)$ for $m>0$. The uniform y projection gives $B_p=4\sin z_p/(2z_p+\sin 2z_p)$. Increasing the series from 384 × 64 to 768 × 128 terms must change the center by less than $10^{-6}$ K. This is a truncation check. The larger sums give **48.527399 °C** and **43.343415 °C**. The numerical peak must occur at the center and differ from the corresponding sum by less than 0.003 K.

For an optional NumPy check, compare all 833 nodes per cooling option with the [full-field Fourier reference](plate-series.md). Pass this example’s output directory as `--case build-plate/results`. The largest continuous errors occur near the cooled edges.

**Refinement.** Compare three center peaks $a,b,c$ in increasing resolution using $\log_2[(a-b)/(b-c)]$ at exactly 8 s. The combined study halves $d$ and quarters $\Delta t$. A second study fixes the mesh and halves only $\Delta t$.

| Check | Nodes | Steps | Order at 250 | Order at 2500 | Accepted range |
|---|---|---|---:|---:|---|
| Joint grid and time | 13 × 5, 25 × 9, 49 × 17 | 128, 512, 2048 | 1.98808 | 1.99676 | 1.90–2.10 |
| Time only | 49 × 17 | 2048, 4096, 8192 | 0.99937 | 1.00005 | 0.95–1.05 |

The first study measures combined convergence of the center value. The time-only study isolates first-order Euler behavior. Both checks apply to this geometry, loading and observation time.
