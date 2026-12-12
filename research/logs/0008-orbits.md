# Log 0008 — Solar motion through three published potentials and a local model

- Date (UTC) 2026-12-12 · Status completed for static trajectories
- Depends on [0006](0006-landscape.md), [0007](0007-density.md), C029, M01
- Run 01f8931 · [plan](0008-plan.md) · [config](../../configs/0008-galactic-orbits.json) · [preparation](../../experiments/0008-galactic-orbits/prepare.py) · [integrator](../../src/orbit.py) · [script](../../experiments/0008-galactic-orbits/run.py) · [manifest](../../results/0008-galactic-orbits/manifest.json)

## Question and design

Do independently specified trajectories repeatedly cross the midplane every 26–27 Myr? The same 128 initial states and one reference state enter each model. The screen requires a mean gap in the band and timing RMS below a quarter cycle in both the 250 and 500 Myr windows. The 1 Gyr extension measures sensitivity to assumed stationarity. No geological ages enter the calculation.

The [literature and input rationale](../astrophysics.md) compare [MWPotential2014](https://doi.org/10.1088/0067-0049/216/2/29), [McMillan](https://doi.org/10.1093/mnras/stw2759) and [Cautun](https://doi.org/10.1093/mnras/staa1017). Galpy 1.12.2 scales (kpc, km/s) are (8, 220), (8.21, 233.1), (8.122, 229). Retain the published parameter sets as discrete field scenarios. The continuous mass draws belong to the independent local field only.

## Equations, units and uncertainty

Use a right-handed inertial frame with x outward at the present Sun, y prograde and z toward Galactic north. At positive lookback time integrate from $(R_0,0,z_0)$ with velocities $(U,-R_0\Omega_\odot,-W)$, reversing the physical velocity. Seed 260008. Independent normal draws for radius (8.23 ± .06 kpc), U (10.5 ± 1.5 km/s), W (7.3 ± .4 km/s), angular speed (30.39 ± .15 km/s/kpc), uniform z from 5 to 25 pc. Reference z is 20.8 pc. Velocity and radius are thus correlated. These are broadened sensitivity distributions, not a joint astrometric posterior.

For the smooth model, $v_c(R)=b+aR$ with reference circular speed $v_0$, slope a and $b=v_0-aR_*$ at $R_*=8.23$ kpc. Use

$$
\Phi=b^2\ln(R/R_*)+2ab(R-R_*)+\tfrac12a^2(R^2-R_*^2)
+\nu_*^2 e^{-(R-R_*)/R_d}(2h)^2\ln\cosh(z/2h).
$$

Here $R_d=3$ kpc, $h=.2$ kpc, and $\nu_*^2$ comes from [0007](0007-density.md). Draw $v_0=234\pm4$ km/s and $a=-2\pm1.5$ km/s/kpc as normals and total local density uniformly over .08–.12. Both force components derive from this potential, including its radial dependence. This is a local approximation.

Use velocity Verlet in physical kpc and Myr at 0.25 Myr steps. Galpy's compiled extension was unavailable on the Windows host. Instead tabulate the Python potentials in (km/s)² over 5–14 kpc and 0–400 pc in steps of 100 and 10 pc respectively. Differentiate a quintic spline and reflect in z. Reject extrapolation. Detect sign changes with linear interpolation. Vertical and radial periods are twice the mean intervals between plane passages and radial extrema respectively. Azimuthal period uses unwrapped angle. Divide fitted crossing residuals by the fitted slope to obtain RMS in cycles. Drift is the difference between older and younger halves of the gap sequence, dropping the middle gap if odd. At each endpoint estimate phase from time since the last passage divided by the most recent complete gap. Circular concentration $R=|\langle e^{2\pi i\phi}\rangle|$ measures agreement between draws, with unity indicating alignment.

## Results

Medians of trajectory means in Myr. Parentheses give the 5th and 95th percentiles at 500 Myr. The last three columns give full oscillation or revolution periods over that window.

| Field | Gap 250 | Gap 500 | Gap 1,000 | Vertical | Radial | Azimuthal |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MWPotential2014 | 54.00 | 53.92 (51.73–56.58) | 54.87 | 107.84 | 210.42 | 278.73 |
| McMillan17 | 45.78 | 46.14 (44.26–47.98) | 45.92 | 92.28 | 167.47 | 235.03 |
| Cautun20 | 47.23 | 47.93 (46.25–49.42) | 47.43 | 95.85 | 178.21 | 247.67 |
| Smooth | 46.31 | 47.06 (42.55–54.24) | 46.60 | 94.12 | 173.82 | 237.15 |

Zero passing trajectories in each set of 128. No complete gap in the 500 Myr ensembles fell in the band (1,130, 1,314, 1,272 and 1,285 gaps respectively). Gaps from one orbit are dependent, and the four fields use paired inputs. These counts cannot support an independent-trial confidence limit. Median maximum heights are 128, 109, 112 and 114 pc. The median maximum radius is 11.35 kpc in the older model versus 9.61 and 9.97 in McMillan17 and Cautun20. The common inertial speed gives a large departure from circular motion in MWPotential2014.

Median within-orbit gap SDs at 500 Myr are 8.11, 3.23, 4.10 and 3.97 Myr. Median older-minus-younger gap changes are +0.54, +0.69, +1.40 and +0.84 Myr. In a static field this can reflect radial sampling and endpoints. Phase concentration from 250 to 1,000 Myr changes from .720 to .289, .794 to .129, .802 to .259 and .098 to .100. The smooth model already has dispersed phase at 250 Myr. Its broader mass variation matters. No secular drift law follows from these finite windows.

[Draws](../../results/0008-galactic-orbits/initial.csv) · [Crossings](../../results/0008-galactic-orbits/crossings.csv) · [Per trajectory](../../results/0008-galactic-orbits/trajectories.csv) · [Ensemble summaries](../../results/0008-galactic-orbits/summary.csv) · [Reference coordinates](../../results/0008-galactic-orbits/reference.csv) · [Checks](../../results/0008-galactic-orbits/metrics.json)

![Reference Solar trajectories](../../results/0008-galactic-orbits/orbits.png)

## Validation and interpretation

Across 80 withheld force samples per field, maximum component discrepancies normalized by the largest sampled absolute component are below 3 × 10⁻⁷. Halving the step changes reference crossing ages through 500 Myr by at most .00061 Myr. Doubling grid spacing changes them by at most .000022 Myr. Energy change divided by 234² stays below 2.6 × 10⁻⁶, fractional angular momentum change below 2.1 × 10⁻¹⁴. [Tests](../../tests/test_orbit.py) check signs, events and independent local motion. Errors from static potentials, shared disk prescriptions, assumed plane and observational systematics are much larger. A long trajectory is an experiment on the equations, not a measured orbit history.

C031–C032. The simple passage explanation fails the prespecified screen. A physical field could still contain harmonics or combinations. [0009](0009-tides.md) tests the tidal tensor itself.

## Reproduction

Run `python -m experiments.0008-galactic-orbits.run` from the [root](../../README.md). The [archived fields](../../data/processed/galactic/) suffice. To regenerate them in a separate checkout, install the galaxy extra and run `python -m experiments.0008-galactic-orbits.prepare`. Metadata include generator and configuration hashes, dependency versions and runtime. Compare held-out forces across builds before replacing any snapshot.
