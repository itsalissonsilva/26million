# Log 0009 — Which frequencies reach the Galactic tidal tensor?

- Date (UTC) 2026-12-12 · Status completed for a first field calculation
- Depends on [0008](0008-orbits.md), M01, M02, M04
- Run 01f8931 · [plan](0009-plan.md) · [config](../../configs/0009-tides.json) · [script](../../experiments/0009-tides/run.py) · [tensor functions](../../src/tides.py) · [manifest](../../results/0009-tides/manifest.json)
- The three pinned galpy potentials, common 0008 draws and reference states. No new astronomical fit.

## Question and equations

What physical acceleration is available to torque comets? For displacement r relative to the Sun, the leading external term is $T(t)\mathbf r$ with $T_{ij}=-\partial_i\partial_j\Phi$ in an inertial basis. For axisymmetry the orthonormal cylindrical Hessian has diagonal $\Phi_{RR},\Phi_R/R,\Phi_{zz}$ and mixed entry $\Phi_{Rz}$. Rotate it into fixed Cartesian axes without fictitious forces. The trace is $-4\pi G\rho$. The primary forcing proxy is vertical compression $-T_{zz}$. It is an even function of z. See [Heisler & Tremaine](https://doi.org/10.1016/0019-1035%2886%2990060-6) and the [review](../astrophysics.md).

The bar scenario adds the exterior quadrupole
$$
\Phi_b=-\tfrac12\epsilon v_*^2 R_*^3
\frac{R^2\cos(2(\phi-\phi_b))}{(R^2+z^2)^{5/2}},\quad
\phi_b=25^\circ-\Omega_b t_{\rm lookback}.
$$
Choose 40 km/s/kpc in the [slow-bar range](https://doi.org/10.1093/mnrasl/slae024), $R_*=8.23$ kpc and $v_*=234$ km/s. The angle and 1% maximum tangential force normalization are sensitivity choices. The quadrupole is trace free outside the source. Its changes to sampled density arise via the perturbed trajectory.

## Method

Integrate as in 0008, sample each Myr, and for each window normalize Hann weights to sum to one. Measure $2|\sum w_j(x_j-\bar x_w)e^{-2\pi i f t_j}|/|\bar x_w|$. Inspect 10–250 Myr and project at fixed 26.5 Myr. Compare the two 500 Myr halves using a common time origin. Zero padding interpolates the spectrum. The independent frequency spacing remains about 0.001 cycles/Myr for 1 Gyr. Report the static ensemble dispersion from 128 draws per model. The bar experiment uses only reference trajectories. No empirical discovery p-value was calculated.

## Results

| Field | Dominant period, static (Myr) | Dominant amplitude | 26.5 Myr, static | 26.5 Myr, bar | Static phase shift between halves (cycles) |
| --- | ---: | ---: | ---: | ---: | ---: |
| MWPotential2014 | 210.1 | 43.65% | .044% | .157% | .193 |
| McMillan17 | 167.2 | 20.74% | .797% | 1.033% | .028 |
| Cautun20 | 178.1 | 24.71% | .205% | .527% | .380 |

The dominant variation follows the radial excursion. Static reference amplitudes at twice the vertical frequency are 7.75%, 15.16% and 15.40%. The corresponding vertical differential acceleration at 50,000 au, using the mean compression, is about 1.02%, 1.39% and 1.29% of Solar gravity at that separation. These ratios do not specify a perihelion shift.

At 26.5 Myr the ensemble median fractions as percentages (5th–95th percentiles) are .066 (.0095–.125), .663 (.144–.872) and .252 (.081–.773). Phase concentrations are .341, .175 and .437. In particular, the comparatively stable McMillan17 reference phase between halves coexists with considerable dispersion across plausible present states. Tiny components also have unstable phases. A fixed projection can include leakage from nearby lines.

[Six tensor entries in Myr⁻²](../../results/0009-tides/tensor.csv) · [Window and trace tests](../../results/0009-tides/windows.csv) · [Spectra](../../results/0009-tides/spectra.csv) · [Combinations](../../results/0009-tides/combinations.csv) · [Draws](../../results/0009-tides/ensemble.csv) · [Checks](../../results/0009-tides/metrics.json)

![Tidal compression in three fields](../../results/0009-tides/forcing.png)

## Validation and interpretation

The maximum bar Jacobi drift normalized by 234² was below 2.5 × 10⁻⁶, using the reversed angular-momentum sign in lookback time. Halving the step changed the normalized complex 26.5 Myr projection by at most 3.1 × 10⁻⁶. Doubling the grid spacing changed it by at most 7.4 × 10⁻⁶. [Tests](../../tests/test_tides.py) compare independent numerical gradients and recover a synthetic amplitude and phase. These tests do not validate stationarity of the Galaxy. Other bar histories, arms, waves, molecular clouds and stellar encounters remain absent.

**C033–C034.** A small oscillatory tidal contribution deserves a dynamical explanation. It is far below the principal term and varies between fields. Follow its transfer in [0010](0010-comets.md) and its spectral origin in [0011](0011-sideband.md).

## Reproduction

Run `python -m experiments.0009-tides.run` using the [root environment](../../README.md) and the committed fields. Seed 260008 for paired initial states.
