# Full-field check against the continuous plate solution

The [edge-cooled plate](cooling-plate.md) has a simple enough geometry to solve by separation of variables. At 8 s the largest temperature errors occur near the midpoints of the cooled edges. Checking only the hottest node would miss them.

## Run the optional check

Follow [the reproduction guide](reproduction.md) on current main. Use the same source revision for the CSVs and the [series checker](../scripts/plate_series.py). This extra check requires NumPy. On Ubuntu 24.04 the system package is `python3-numpy`. No SciPy, plotting package or additional C++ build is needed.

```bash
OPENBLAS_NUM_THREADS=1 python3 -B scripts/plate_series.py --case build-study/check-01/cooling
```

If you ran just `scripts/cooling_plate.py`, pass its output directory to `--case`. The checker reads `summary.csv` and `field.csv`, writes no files and exits nonzero on a failed check. It solves for the continuous temperature independently of the C++ update and the discrete reference. One BLAS thread is enough for these small matrix products.

| Edge coefficient h, W/(m² K) | Center reference, °C | Center error, K | Largest absolute error over 833 nodes, K | Stored heat reference, J | Convective loss reference, J |
|---:|---:|---:|---:|---:|---:|
| 250 | 48.52739942 | 0.000632 | 0.000810 | 153.546633 | 6.453367 |
| 2500 | 43.34341509 | 0.002691 | 0.003752 | 110.478399 | 49.521601 |

The numerical solution stores about 0.00282 J and 0.00526 J more than the continuous solution in the two cases. The convective losses decrease by the same amounts to within roundoff and series truncation. A small energy residual can coexist with a spatial or temporal discretization error.

## Continuous solution

Shift the origin to the center, so $|x|\le a=0.030$ m and $|y|\le b=0.010$ m. The depth is $d=0.003$ m. With diffusivity $\alpha=k/C$, volume $V=4abd$ and heating rate $S=3P/(CV)$ inside the central third, the rise $\theta=T-25$ obeys

$$
\partial_t\theta=\alpha\nabla^2\theta+S\,\mathbf{1}_{|x|<a/3}.
$$

The initial rise is zero. The ends at $x=\pm a$ are insulated. The long edges obey $-k\,\partial_n\theta=h\theta$ using the outward normal. Symmetry leaves only even modes. For $m,n=0,1,\ldots$, define

$$
\mu_n\tan\mu_n=hb/k,\qquad n\pi<\mu_n<(n+1/2)\pi,\qquad
\lambda_{mn}=\alpha[(m\pi/a)^2+(\mu_n/b)^2].
$$

The solver for these roots bisects the phase $\mu_n-n\pi$ using sine and cosine to avoid tangent poles. Project the heater indicator onto cosines in $x$ and the constant function onto the Robin eigenfunctions in $y$.

$$
X_0=\tfrac13,\qquad X_m=\frac{2\sin(m\pi/3)}{m\pi}\quad(m>0),\qquad
Y_n=\frac{2\sin\mu_n}{\mu_n+\sin\mu_n\cos\mu_n}.
$$

Integrating each mode with constant forcing gives $E_{mn}(t)=(1-\exp(-\lambda_{mn}t))/\lambda_{mn}$ and

$$
\theta(x,y,t)=S\sum_{m,n\ge0}X_mY_n E_{mn}(t)\cos(m\pi x/a)\cos(\mu_n y/b).
$$

The source has jumps at the two heater edges. A truncated expansion of the source itself can oscillate there. The temperature series includes the additional decay factor $E_{mn}$ and converges absolutely. It uses the full continuous heater interval. The discrete case assigns half the source to nodes straddling either heater edge.

## Energy and accuracy checks

Integrating across the length cancels every mode with $m>0$. With $s_n=\sin\mu_n/\mu_n$, the volume integral gives stored heat. A separate time integral of outward heat flux on both cooled edges gives cumulative loss.

$$
Q_{\mathrm{stored}}=CV S X_0\sum_n Y_n s_n E_{0n}(t),
$$

$$
Q_{\mathrm{loss}}=4adh S X_0\sum_n Y_n \cos\mu_n\,\frac{t-E_{0n}(t)}{\lambda_{0n}}.
$$

The checker requires their sum to match $Pt=160$ J within $10^{-9}$ J. Each numerical energy must agree with its own continuous reference within 0.01 J. It also cross-checks the exported field against the reported mean, peak and energy balance using the nodal control volumes.

The checker doubles the mode counts from $6144\times768$ to $12288\times1536$. The largest observed change was below $1.2\times10^{-10}$ K. A separate conservative bound covers the omitted modes. Write $B_i=hb/k$. For positive indices, $|X_m|\le 2/(m\pi)$ and $|Y_n|\le 2 B_i/(n\pi)^2$ by the Robin condition. Also $|Y_0|\le 2$ and $E_{mn}\le 1/\lambda_{mn}$. Sum first over $m\ge M$ with all $n$, then over $m<M$ with $n\ge N$. Bounding the resulting tails by integrals gives

$$
\epsilon \le
\frac{Sa^2(2+B_i/3)}{\alpha\pi^3(M-1)^2}+
\frac{2S B_i b^2[1/3+(2/\pi)(1+\log(M-1))]}{3\alpha\pi^4(N-1)^3}.
$$

This is a temperature truncation bound for exact arithmetic. It excludes floating-point roundoff and physical modeling error. For the fine sum it is below $4.12\times10^{-8}$ K. The checker requires both a change below $10^{-8}$ K and a tail bound below $5\times10^{-8}$ K. After adding the bound, the maximum nodal error must stay below 0.005 K and the center error below 0.003 K. These thresholds apply to this geometry, source, mesh and end time. A hardware experiment would need separate validation.
