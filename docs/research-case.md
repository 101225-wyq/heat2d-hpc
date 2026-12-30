# Time refinement and heat balance in a composite plate

How much energy does a plate store during the first 0.2 s of heating? Repeat the experiment with a cooler hot wall, then check how much the time step affects the answer. This is a synthetic verification case. The only inputs are the [two-layer CSV](../examples/two_layer.csv) and the left wall temperature.

## Run and save

From the repository root on Linux, use a C++17 compiler, CMake 3.22+, Ninja and Python 3.10+ with the standard library. The [script](../scripts/research_case.py) runs the serial C++ executable four times per wall temperature.

```bash
cmake -S . -B build-study -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build-study --target heat2d_material -j 2
python3 -B scripts/research_case.py --build build-study --csv build-study/hot100.csv
python3 -B scripts/research_case.py --build build-study --hot 60 --csv build-study/hot60.csv
python3 -B tests/research_case.py
```

Omit `--csv` to print results only. Output files must be new. Save the CSV files with the source revision, compiler version and build options. Change `--hot` to any integer from 40 to 200 °C. That changes the driving temperature difference while keeping the material properties and explicit stability limit fixed.

## Physical setup

Use the [composite plate](examples.md#2-two-materials-and-an-internal-heat-source) with dimensions 1 m × 1 m × 1 m. The left and right halves have conductivities 1 and 4 W/(m K), volumetric heat capacities 4 and 1 J/(m³ K), and sources 32 and 8 W/m³. The horizontal walls are insulated. Initially the entire plate is at 20 °C except the left wall, already at its fixed hot temperature. The right wall remains at 20 °C. The instantaneous act of setting the initial left wall falls outside the measured interval.

All six x nodes and all three y nodes stay fixed in space. The largest step, 0.002 s, is below the explicit limit of about 0.00376923 s. For example, reproduce the coarsest field directly with

```bash
build-study/heat2d_material solve examples/two_layer.csv 100 0.002 D:100 D:20 N:0 N:0
```

## Energy accounting

The 2D solver provides the **final temperatures**. Volume-weight all 18 nodes using x widths (0.1, 0.2, 0.2, 0.2, 0.2, 0.1) m and y widths (0.175, 0.5, 0.325) m. For nodal volume $V_i$, the measured change in stored energy and the generated heat are

$$
\Delta E=\sum_i C_i V_i(T_i^{N}-T_i^0), \qquad E_Q=t_f\sum_i Q_i V_i=4\ \mathrm{J}.
$$

An independent **1D network** in Python uses 40-digit decimal arithmetic. With insulated horizontal walls and no variation along y, each vertical column has one temperature. For a cross section of 1 m² the five thermal conductances are (5, 5, 8, 20, 20) W/K. At the interface, two 0.1 m half cells in series give $1/(0.1/1+0.1/4)=8$ W/K. Each explicit update uses old-time heat rates and the control-volume heat capacities, as in the [worked reference](examples.md#2-two-materials-and-an-internal-heat-source).

The network also integrates external heat, positive into the domain. The two fixed-temperature half cells generate 3.2 W and 0.8 W respectively. Their stored energy stays constant, so these powers must be subtracted when inferring heat supplied by the thermostats.

$$
E_L=\Delta t\sum_{n=0}^{N-1}[5(T_L-T_1^n)-3.2], \qquad
E_R=\Delta t\sum_{n=0}^{N-1}[20(T_R-T_4^n)-0.8].
$$

The residual is $\Delta E-E_Q-E_L-E_R$. Wall integrals come from the independent reference history. The solver CLI emits only the final field. Omitting the left half-cell correction alone produces a 0.64 J imbalance. A field error can still conserve total energy, so the script checks every individual temperature too.

## Expected results

Rounded values for the 100 °C wall follow. The CSV also gives the maximum absolute difference from the discrete reference, generated heat and signed residual. Use unrounded data for comparisons.

| Steps | Δt (s) | Stored change (J) | Left (J) | Right (J) | Time order |
|---:|---:|---:|---:|---:|---:|
| 100 | 0.002 | 49.659247 | 51.861068 | −6.201821 | |
| 200 | 0.001 | 49.583058 | 51.820350 | −6.237292 | |
| 400 | 0.0005 | 49.545090 | 51.800038 | −6.254948 | 1.00127 |
| 800 | 0.00025 | 49.526138 | 51.789895 | −6.263757 | 1.00065 |

At 800 steps, lowering the hot wall to 60 °C reduces the stored change to **25.652007 J**. The heat source still adds 4 J. The coarsest 100 °C run stores about 0.133 J more than the finest run even though both close their discrete budgets.

At fixed final time let $D_N=\|T_N-T_{2N}\|_\infty$, where $T_N$ is the C++ field after $N$ steps. The row for $4N$ reports $\log_2(D_N/D_{2N})$. Three levels are needed for the first estimate. The script requires both estimates in [0.95, 1.05], every field error at most $10^{-12}$ K, and every absolute energy residual at most $10^{-12}$ J. The order measures temporal self-convergence on this grid. Neither the discrete reference nor budget closure bounds spatial error or validates material properties against measurements.

The [negative tests](../tests/research_case.py) exercise corrupt output, non-finite data, an energy-neutral pair of temperature errors and the omitted wall correction. If the input geometry or properties change, rederive the network, control volumes and stability bound before interpreting the results.
