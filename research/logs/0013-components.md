# Log 0013 — Which Galactic components supply the lower tidal sideband?

- 2026-12-14 UTC (13 December in São Paulo) · Completed for the static models below.
- [Plan 5cc9d18](0013-plan.md) · [Inputs 43a7a78](../../data/manifests/mcmillan.json) · Run bcf55a9 · [Configuration](../../configs/0013-components.json) · [Run manifest](../../results/0013-components/manifest.json)
- Depends on [0008](0008-orbits.md), [0009](0009-tides.md), [0011](0011-sideband.md), [0012](0012-profile.md), M11 and C037–C040.

## Question

The lower sideband identified in 0011 could reflect a cusp introduced by the assumed vertical stellar profiles. It could also be a feature of the thin gas layers or of several forces acting together. Can we separate these effects on one orbit? How far do the period and strength move under the published astronomical uncertainties? A stable period of 26–27 Myr was never a requirement. The historical interval is reported descriptively. We used no event dates, no phase optimization, no frequency scan and no test of geological significance.

## Data and selection

[McMillan (2017), Tables 2–4](https://arxiv.org/pdf/1608.00971) gives a reference model, moments and correlations. We used [the original main chain](https://doi.org/10.5281/zenodo.6219842) rather than approximating those correlations. Its 499,999 rows represent 5,731,769 steps. We sampled 512 whole rows with replacement proportional to residence, seed 260013. All sampled indices happened to be distinct. These draws propagate a particular static mass model and its inferred Solar state. They inherit its treatment of the masers, distance prior, halo and disks.

The [archive notes and unit checks](../data_inventory.md) matter. The chain's weighted mean Solar peculiar velocity is (8.619, 13.941, 7.147) km/s after converting from kpc/Myr. Its circular speed is already in km/s, averaging 232.816. Treating the archived vertical-force column as an acceleration and converting to $|K_z|/(2\pi G)$ gives 74.82 ± 4.93 M☉/pc². These recover Table 2 to the quoted precision. We did not use the archive's derived stellar-mass column. The script uses the physical component parameters directly.

Each draw uses its own $R_0$, $U,V,W$, $v_\phi=v_0+V$ and an independent uniform height of 5–25 pc from 0008. The fixed-state control uses the same mass draws with the original 0008 reference state. This deliberately breaks mass–velocity correlations and measures sensitivity. The reference calculation retains 0008’s $R=8.23$ kpc, $z=20.8$ pc, $U=10.5$, $W=7.3$ and $v_\phi=30.39R$ in km/s, distinct from the mass model's unit radius 8.21 kpc. Gas columns are rounded in the galpy reference and use the archive's slightly finer values in the draws.

## Force and spectrum

Use the inertial right-handed Galactocentric axes of 0008, reversing velocities for positive lookback time in Myr. [The field solver](../../src/mcmillan.py) separates four disks, the oblate bulge and the spherical NFW halo. With distances in kpc and velocities in km/s, $G=4.302\times10^{-6}$ reproduces the archived galpy 1.12.2 normalization. The disks have $\Sigma(R)=\Sigma_0\exp(-R/R_d-R_m/R)$ and normalized vertical density $h(z)$. For $r^2=R^2+z^2$, split off $4\pi G\Sigma(r)H(z)$, where $H''=h$ and $H(0)=H'(0)=0$. The residual density is

$$
[\Sigma(R)-\Sigma(r)]h-\Sigma''(r)H-\frac{2\Sigma'(r)}{r}(H+zH').
$$

The [galpy disk expansion](https://docs.galpy.org/en/latest/reference/potentialdiskscf.html) is linear in this residual. We evaluate its even axisymmetric basis with a matrix projection (30 radial terms and degrees below 30, scale 2.5 times the unit radius). The bulge uses 20 radial terms and degrees below 10 at 0.1 times that radius. The halo is analytic. We use the same quintic tensor splines as 0008, treating the large height-independent potential separately to avoid numerical cancellation. Both radial and vertical forces change with the density law.

[The integrator and spectral routines](../../src/tidal_components.py) use a 0.25 Myr Cartesian velocity Verlet step over 4 Gyr to resolve frequencies in static fields. Each orbit gives $f_z,f_R$ in cycles/Myr from linear fits to plane crossings and radial extrema. The 1 Myr output samples give $K_i=\partial_z^2\Phi_i$ in Myr⁻² on that **same total-field orbit**. With unit-sum Hann weights, $f=4f_z-f_R$ and $\bar K=\sum_i\bar K_i$,

$$
c_i=\frac{2}{\bar K}\sum_j w_j(K_{ij}-\bar K_i)e^{-2\pi i f t_j},\qquad
C=\sum_i c_i,\qquad |C|^2=\sum_i|c_i|^2+\sum_{i<j}2\Re(c_i c_j^*).
$$

The signed share $\Re(c_i C^*)/|C|^2$ projects each amplitude onto the total. Shares sum to one. The cross terms describe line power in this normalization. Neither measure is a fraction of the Galactic mass. Deleting a component would also change the orbit. Phases use the present as origin. The peak of a cosine term occurs at $-\arg C/(2\pi f)$ modulo its period in lookback time.

## Reference attribution

The reconstructed reference has $P_z=91.391$ and $P_R=167.316$ Myr. The lower sideband at **26.461 Myr** has amplitude **0.7991%** of the mean compression (0.004400 Myr⁻²). The fourth vertical harmonic and upper sideband have amplitudes 2.292% and 1.221%. All three describe the calculated gravitational field.

| Source | Modulus (% of total mean) | Signed amplitude share (%) | Phase relative to total (rad) |
| --- | ---: | ---: | ---: |
| Thin stellar disk | 0.44478 | 55.66 | −0.000006 |
| Thick stellar disk | 0.02053 | 2.57 | +0.000005 |
| Atomic gas | 0.15324 | 19.18 | +0.000003 |
| Molecular gas | 0.18056 | 22.60 | +0.000011 |
| Bulge | 0.00000072 | 0.00009 | +0.070 |
| Halo | 0.00000212 | 0.00026 | +0.051 |

The **thin stellar disk** contributes most. The gas layers together supply **41.77%**. All 15 pair terms are positive. In dimensionless squared amplitude the separate powers sum to $2.5434\times10^{-5}$ and the coherent total is $6.3858\times10^{-5}$. Interference supplies 60.17% of that total, giving **2.511 times** the incoherent power. The largest cross terms pair thin stars with H₂ and H I. The amplitude reaches essentially the sum of the individual moduli. The tiny spheroid phases are numerically fragile. Strong alignment is plausible for even functions of the same orbital angles in a stationary symmetric potential. It supplies no evidence that the Galaxy maintains those phases over time.

[Six complex coefficients and phase offsets](../../results/0013-components/components.csv) · [All pair terms](../../results/0013-components/interference.csv) · [Reference, controls and validation](../../results/0013-components/reference.csv)

![Reference contributions and power cross terms](../../results/0013-components/attribution.png)

## Perturbing the profiles

Write $h=\mathrm{sech}^2(z/d)/(2d)$ for a smooth layer. A stellar exponential of scale $h_*$ has the same central density for $d=h_*$, or the same rms height for $d=\sqrt{24}h_*/\pi$. The original gas layers already have smooth profiles with $d=2|z_d|$. The alternative Gaussian has standard deviation $d\sqrt{2/\pi}$, preserving central density and column. These changes solve the full modified fields. A second calculation evaluates each modified curvature along the unchanged native orbit at its original frequency.

| Field | Own period (Myr) | Own amplitude (%) | Frozen-orbit amplitude (%) | Force at 100 pc in M☉/pc² | ΔΦ to 400 pc in (km/s)² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Native | 26.461 | 0.799 | 0.799 | 19.75 | 326.1 |
| Smooth stars, equal central density | 25.422 | 0.301 | 0.334 | 21.13 | 359.7 |
| Smooth stars, equal rms height | 29.086 | 0.414 | 0.385 | 16.90 | 296.1 |
| Gaussian gas | 26.337 | 0.676 | 0.683 | 19.92 | 328.6 |
| Central-density match for stars and gas | 25.315 | 0.202 | 0.232 | 21.30 | 362.2 |

For these five profiles the thin, thick, H I and H₂ columns at 8.23 kpc remain 33.31, 11.99, 10.08 and 2.10 M☉/pc². Force is expressed as $|\partial_z\Phi|/(2\pi G)$, which also depends on radial gradients. See the reference rows for 25–1100 pc and the circular curve at 7–10 kpc. The Sun reaches about 110 pc on the native orbit. Matching both column and plane density still changes the tide at these heights. In the smooth stellar case at fixed central density, the gas layers supply about 93% of the line. The large suppression of the isolated exponential in 0012 cannot be applied to the entire mass model.

Two additional controls isolate sensitivities. Reducing the radial span from 1.413 to 0.00688 kpc at fixed initial angular momentum suppresses the sideband by a factor of 187 to 0.00426%. The guiding orbit retains some coupled motion. Separately, scaling both gas masses by 0.7 or 1.3 gives 28.742 or 24.591 Myr with amplitudes of 0.932% or 0.681%. This brackets a change considered by McMillan without refitting the other masses. These endpoints have no assigned probabilities.

## Conditional uncertainty

Median (5th–95th percentiles) over 512 draws, always at the model's own lower frequency. The last two columns count astronomical agreement with both local measurements defined below and the median period within that subset.

| Scenario | Period (Myr) | Amplitude (% of mean) | In 26–27 Myr | Local overlap | Median in overlap (Myr) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Native joint draws | 25.78 (23.95–28.18) | 0.609 (0.379–0.987) | 134 | 112 | 26.95 |
| Smooth stars, equal central density | 24.80 (23.01–27.08) | 0.215 (0.087–0.429) | 61 | 24 | 27.60 |
| Smooth stars, equal rms height | 28.42 (26.74–30.56) | 0.300 (0.132–0.580) | 39 | 228 | 28.26 |
| Gaussian gas | 25.68 (23.86–28.01) | 0.520 (0.328–0.834) | 123 | 97 | 26.98 |
| Both central densities matched | 24.69 (22.93–26.92) | 0.142 (0.053–0.307) | 57 | 23 | 27.47 |
| Native mass draws, Solar state fixed | 26.49 (24.22–29.08) | 0.805 (0.574–1.052) | 122 | 120 | 27.80 |

The thin stellar disk has the largest modulus in **512/512 native draws**. Its median signed share is 57.85% (43.62–72.14%). Every native draw has net constructive interference, with 490 having every pair positive. Median coherent power is 2.416 times the incoherent sum (1.805–2.958). All four alternative profiles weaken the sideband in every paired draw. Changing the stellar vertical law transfers dominance to gas. For example, H₂ dominates in 500 of the 512 central-density matched stellar cases and H I in the remaining 12.

The native historical-band fraction is 26.2% with a Monte Carlo standard error of 1.9 percentage points conditional on the saved chain. The two random halves' median periods differ by 0.034 Myr. Neither diagnostic addresses the original chain's mixing or uncertainty in the model family. A single orbital band can readily miss the power. At the **fixed** reference frequency the median amplitude is only about 0.0011% over the 4 Gyr record. Phase concentration across draws is 0.176 there and 0.960 at each orbit's own frequency. Small amplitudes, shared present states, finite-window leakage and the choice of time origin affect both. These are not measurements of coherence in a time-dependent Galaxy.

![Model-dependent period, amplitude and vertical potential distributions](../../results/0013-components/uncertainty.png)

[Counts and phase diagnostics](../../results/0013-components/summary.csv) · [Percentiles](../../results/0013-components/quantiles.csv) · [All orbits](../../results/0013-components/ensemble.csv.gz) · [All component projections](../../results/0013-components/draw_components.csv.gz) · [All pairs](../../results/0013-components/draw_interference.csv.gz)

## Astronomical checks

Apply the two separate ±2 quoted-error screens specified before integration. [Holmberg & Flynn (2000)](https://doi.org/10.1046/j.1365-8711.2000.02905.x) inferred local dynamical density 0.102 ± 0.010 M☉/pc³ from Hipparcos. [Widmark et al. (2021)](https://arxiv.org/pdf/2105.14030), after Eq. 30, obtained a 400 pc potential difference of 301.8 ± 6.0 (km/s)² from the Gaia phase spiral. Use the analytic source density at the plane and the integrated model potential at the same radius. Neither check directly resolves the shape at 25–100 pc.

The native reference gives 0.1136 M☉/pc³ and 326.1 (km/s)². The latter is **4.05 quoted errors high**. This is a tension under a specific measurement model. It is not a rejection at a calibrated significance. The native draws pass the density and potential screens individually in 410 and 112 cases. The potential screen largely controls the intersection. [McMillan Eq. 16](https://arxiv.org/pdf/1608.00971) already uses the 1.1 kpc constraint of 71 ± 6 M☉/pc². It is a consistency check only and removes no further cases from any intersection.

An exploratory cross-tabulation in the [output audit](../../results/0013-components/audit.json) illustrates the limitation. Of 112 native draws meeting both local screens, 59 have periods in 26–27 Myr. Of 228 rms-matched stellar draws meeting both, zero do. The rms-matched scenarios reuse mass draws from a model fitted with exponential stars. Relative counts do not supply posterior odds. These subset counts are a diagnostic of how the assumed profile interacts with external constraints. Neither vertical law has been selected. A joint fit with explicit tracer systematics may change these distributions considerably.

## Validation and limitations

The six-component potential reproduces the 0008 galpy grid to $3.3\times10^{-10}$ (km/s)² or better. The largest withheld radial and vertical force errors divided by the corresponding maximum absolute force are below $6.4\times10^{-11}$ and $2.8\times10^{-7}$. The native reconstructed circular speeds differ from the chain by a median +0.0054 km/s and the force-equivalent columns at 1.1 kpc by −0.122 M☉/pc². Small systematic differences remain between the finite basis, gravitational constants and the original GalPot calculations.

The 0011 reference period differs by less than $10^{-9}$ Myr and the normalized amplitude by less than $7\times10^{-11}$. Across all five reference profiles, halving the step changes periods by at most 0.000071 Myr, and halving the grid spacing changes them by less than 0.000001 Myr. Increasing the disk expansion from 30 to 40 and doubling its quadrature orders has a larger effect, up to 0.020 Myr and 0.00245 percentage points of mean compression. Numerical precision is much finer than the spread among mass and shape assumptions.

Across runs the largest fractional energy drift relative to 234² is below $2.2\times10^{-6}$ and the largest fractional angular momentum change below $4.2\times10^{-14}$. Before CSV rounding, relative errors in complex and power closure are below $3\times10^{-12}$. [Metrics](../../results/0013-components/metrics.json) and [tests](../../tests/test_components.py) include phase sign, constructive and destructive terms, a constant null, normalized columns, vertical curvature and domain bounds. The additional [table audit](../../experiments/0013-components/audit.py) recomputes all pair terms and the coherent total from stored real and imaginary parts. All 3,072 trajectories are present.

As an additional implementation check, we [constructed the six potentials separately in galpy](../../experiments/0013-components/validate.py). At three locations per component the maximum relative errors in potential and vertical curvature were $5.87\times10^{-11}$ and $2.15\times10^{-5}$ respectively. The largest curvature error occurs in H₂ at 20.8 pc. This [direct comparison](../../results/0013-components/galpy-check.csv) uses the same basis conventions, so it checks the implementation without independently testing the mass model. The Windows galpy extension was unavailable. The Python fallback emitted warnings at the zero-radius initialization probe and at large arguments of cosh during quadrature. All 18 comparisons were finite. The primary solver uses neither the galpy extension nor these scalar evaluations.

## Interpretation and evidence ledger

[C042–C046](../../FINDINGS.md) separate the reproducible reference attribution, conditional uncertainty, profile sensitivity, local constraint check and angular momentum control. M11 is possible as a frequency combination of a stationary orbit. The result supplies little support for a uniquely preferred 26.46 Myr period. The stellar contribution is strongest in the native field, while the molecular and atomic layers can carry a weaker signal even when the stellar cusp is removed. The near-plane mass distribution is therefore a source of uncertainty in both the frequency and the forcing amplitude. No new evidence of comet injection or terrestrial impacts follows. C010 and C041 remain open.

## Reproduction

From the repository root in the [documented Python environment](../../README.md), use the committed [input sample](../../data/processed/galactic/mcmillan-draws.csv) and [driver](../../experiments/0013-components/run.py). The recorded full run took about 256 seconds on this host. The pilot writes only temporary calculation products. No geological data or network access are needed for the main run after installation.

```sh
python -m pip install -e ".[test,dynamics]"
python -m pytest -q -p no:cacheprovider
python -m experiments.0013-components.run --pilot
python -m experiments.0013-components.run
python -m experiments.0013-components.audit
python experiments/0002-inputs/verify.py
```

To regenerate the draw sample from the 184 MB public archive with curl available, run `python -m experiments.0013-components.prepare` before the analysis. To reproduce the additional component check, install `python -m pip install -e ".[galaxy]"` and run `python -m experiments.0013-components.validate` using the same galpy gravitational normalization (original installation without Astropy). [Figures](../../experiments/0013-components/figures.py) are generated automatically. In the tables, amplitudes are fractions of the total weighted mean, angles are radians except for the half-window phase shift in cycles, and energies are normalized by a reference speed squared. Draw numbers index the compact CSV from zero. Negative draw IDs denote controls or reference calculations.

## Next question

Which independently inferred stellar and gas profiles reproduce the observed vertical force over the actual orbit? Refit the mass models under a common likelihood, check height-dependent selection and disequilibrium against withheld stellar tracers, and evaluate the sideband only after freezing the fits. This should distinguish genuine constraints from the sensitivity to a chosen profile matching rule.
