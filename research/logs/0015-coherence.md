# Log 0015 — Phase memory of the lower tidal sideband in a moving Galaxy

- 2026-12-14 UTC · Completed · [0009](0009-tides.md), [0011](0011-sideband.md), [0013](0013-components.md) and [0014](0014-refit.md), C034, C041 and C047–C050
- [Plan](0015-plan.md) 3143f44 · [Settings](../../configs/0015-coherence.json) · [Field](../../src/moving_galaxy.py), [phase estimator](../../src/phase_coherence.py), [integration](../../experiments/0015-coherence/run.py) and [report](../../experiments/0015-coherence/report.py) 86271e0
- [Supplementary plan](0015-audit-plan.md) a5e302f · [Audit](../../experiments/0015-coherence/audit.py) 4fca619 · [Timing control](../../experiments/0015-coherence/proxies.py) 3de9908 · [Measurement sources](../data_inventory.md) · [Input hashes](../../results/0015-coherence/manifest.json)

**Finding.** The simulated 26.46 Myr component loses predictive timing across the allowed present states. In the combined moving models, only 7.5–17.7% of the weight remains within one eighth cycle of each orbit’s own static tidal prediction at 500 Myr. Estimates of the physical drift depend strongly on the phase diagnostic. [Results](#results) · [Timing bias](#can-a-moving-oscillation-centre-bias-the-crossing-clock)

## Question and controls

A static potential can produce a narrow 26.46 Myr tidal feature for one present state. Two uncertainties affect its predictive value. The first is the distribution of frequencies allowed by current measurements. The second is phase drift caused by changes to the field during an orbit. We test them separately. No extinction or impact dates enter this investigation. The initial spectral identification remains exploratory.

Pair each prescribed history with its own static trajectory. The four primary 0014 families have 512 states each. Use the same initial states, mass models, [full-mass weights](../../results/0014-refit/census_weights.csv) and archived $f_i=4f_{z,i}-f_{R,i}$ in every scenario. The [native McMillan17 reference](../../results/0013-components/reference.csv) remains separate. It uses $f_*=1/26.4611607451$ Myr⁻¹. No period cut or phase selection. Results across families share inputs. The weights encode the 0014 astronomical assumptions. They supply no probabilities for our perturbation histories.

### A rotating bar in a tilting disk

Use the 0013–0014 expansion and quintic interpolation, in kpc, km/s and Myr. Let $t$ be positive lookback time, $C$ the conversion from km/s to kpc/Myr and $Q$ rotation about the present centre–Sun axis by inclination $i(t)$. At present the Sun is at $(R_0,0,z_0)$, positive y is along rotation and z points north. The coordinate velocity for integration is $C(U,-v_\phi,-W)$. Hold this inertial state fixed across the comparisons. The disk coordinates $(X,Y,Z)=Q^\top\boldsymbol{x}$ give $R^2=X^2+Y^2$ and $Z$ is the signed height **relative to the moving plane**. Define

$$
\begin{aligned}
i(t)&=-C\eta\int_0^t g(u)\,du,\\
\phi_b(t)&=\phi_0-C(\Omega_0t+\dot\Omega_{\rm lb}t^2/2000),\\
\Phi_b&=-\frac{\alpha v_c^2 R_0^3}{3}
\frac{(X^2-Y^2)\cos(2\phi_b)+2XY\sin(2\phi_b)}{(R^2+Z^2)^{5/2}} .
\end{aligned}
$$

Here $g=1$ except in the fading scenario, where $g(t)=\exp[-(t/200)^2]$. Speeds and tilt rates are km/s/kpc and the positive lookback speed derivative is per Gyr. The sign convention gives positive **forward** vertical tilt velocity at positive y. At $R_0$ the quadrupole maximum radial force fraction is $\alpha=0.01$ and the tangential fraction is $2\alpha/3$. This convention differs from the tangential normalization in 0009.

- [Wegg & Gerhard](https://doi.org/10.1093/mnras/stt1376) give a present angle of $27\pm2$ degrees. Adopt $35.5\pm0.8$ for the [present speed](https://doi.org/10.1093/mnras/stab1094) and $4.5\pm1.4$ for [slowing](https://doi.org/10.1093/mnras/staa3585). The adopted radial strength follows a [published simulation](https://arxiv.org/pdf/2011.01233) and is a modelling choice. We omit its higher multipole.
- The [Thomas et al. preprint](https://arxiv.org/abs/2609.05615) infers a current tilt rate $\eta=0.24\pm0.04$ about the centre–Sun axis from Gaia. Extending it for 500 Myr gives a reference inclination change of about 7°. The history, rigidity and equality of the stellar kinematic and gravitational tilts are assumptions. The spherical halo is rotation invariant. The flattened bulge and disks tilt together. Local bending, breathing, spiral transients, satellite wakes and cloud encounters are absent.
- Use static, slowing bar, tilt alone and both. For the combined case separately remove slowing, use a [faster constant pattern](https://doi.org/10.1093/mnras/stz1827) of $41\pm3$, increase $\alpha$ to 0.015, reverse the tilt, or let it fade. Draw parameters independently with Gaussian scatter, seed 260015, paired across histories. The [draws](../../results/0015-coherence/draws.csv) preserve identity. The bar measurements share assumptions about resonances, streaming and Solar motion. Independence and linear slowing are approximations.

The [inertial solver](../../src/moving_galaxy.py) evaluates the moving potential at each 0.25 Myr velocity Verlet step. The force is $-C^2Q\nabla(\Phi_0+\Phi_b)$ and the relative-acceleration tensor is $T=-C^2QH(\Phi_0+\Phi_b)Q^\top$ in Myr⁻². Gradients and Hessians inside the rotations are in disk coordinates. We use $K=-T_{zz}$ and separately measure $-\boldsymbol n^\top T\boldsymbol n$ for $\boldsymbol n=Q\boldsymbol e_z$. Simply rotating a stored tensor would miss the change in the trajectory. In relative height the exact kinematic identity
$$
Z''=\boldsymbol n\cdot\boldsymbol{x}''-2i'Y'-i''Y+(i')^2Z
$$
explains why even a slow tilt can matter. The present reference magnitude of the second term is about $1.26\times10^{-4}$ kpc/Myr², equivalent to a static shift of roughly 27 pc at the reference vertical frequency. This scale estimate ignores the changing azimuth and restoring force.

### What phase is being tested?

Sample every Myr. Each local fit uses a 250 Myr symmetric window (251 samples), repeated at 350 Myr. Local centres span 0–500 Myr at 25 Myr spacing. To avoid extrapolating through an endpoint we integrate independently from the present to −200 and +700 Myr. Negative times are simulated future padding. These local estimates use information outside the target interval, including the future near zero. The **past-only** check uses [0,250], [250,500] and [0,500] Myr directly.

At each centre $s$ fit cosine and sine at $f_i$ in local time $t-s$ with a constant, a linear trend and the twelve frozen neighbouring harmonics in the [configuration](../../configs/0015-coherence.json). Solve by singular value decomposition. Define
$$
c_i(s)=100(a-ib)e^{-2\pi i f_i s}/\overline K_s,\qquad
d_i(s)=\arg[c_i(s)c_i(0)^*]/(2\pi).
$$
The mean is taken in that window. The complex modulus is a local semiamplitude in percent. Positive phase denotes advance in lookback time. The two residuals in cycles, wrapped into $[-0.5,0.5)$, are

$$
\delta_{\rm pair}=d_{\rm perturbed}-d_{\rm static},\qquad
\delta_{26}=d_{\rm perturbed}+(f_i-f_*)s .
$$

The second statistic follows each trajectory's component and compares its advance with a fixed clock. Regressing on the fixed frequency alone could instead pick up a different nearby line. Both statistics set initial errors to zero. This deliberately optimistic test omits uncertainty in the actual initial phase.

Independently index successive zeros of $Z$ and $dR/dt$ in half cycles, linearly interpolating events and then fractional cycles between bracketing events. Form $4\Delta\theta_z-\Delta\theta_R$ in cycles and subtract either the paired static advance or $f_*s$. A perturbed radial motion can develop extra turning points. The crossing statistic tests orbital timing, while the complex coefficient tests the measured curvature. Neither is an exact action-angle solution for a nonstationary field.

For weights $w_i$, phase concentration is $\mathcal R=|\sum w_i e^{2\pi i\delta_i}|/\sum w_i$. A common offset can give unity despite poor timing. Also report the fraction within ±1/8 cycle of zero (about 3.31 Myr at the reference period). Strong retention requires $\mathcal R\ge0.8$ **and** fraction at least 0.8 for both estimators at both 250 and 500 Myr. Require 80% static phase recovery against 0014 at centres 0, 250 and 500. Require all four families for robustness. Missing clock brackets count against retention. A weak phase is retained and flagged when either endpoint has less than a quarter of the archived semiamplitude. Thresholds are descriptive, with no significance test or search for a best frequency.

## Results

**No primary mass family retained strong phase alignment with the fixed 26.46 Myr clock.** Allowing each state its own static frequency improves alignment, but the combined bar and tilt still fail the paired test in all four families. The data support loss of predictive timing under the prescribed uncertainties. They do not establish how quickly an individual physical Fourier component decoheres in the real Galaxy.

### The period distribution alone

With initial phases aligned by construction, use the archived static frequencies alone. The [resultant](../../results/0015-coherence/agreement.csv) of $\exp[2\pi i(f_i-f_*)t]$ is 0.020–0.083 at 250 Myr and 0.024–0.074 at 500 Myr across the four families. This effect requires no change to the potential. Directly measuring the static simulations gives 0.023–0.094 and 0.031–0.076. Under the combined perturbations the direct fixed-clock resultants are 0.118–0.290 and 0.039–0.097. These values are not monotone in lag or perturbation strength. Partial realignments are possible.

![Phase concentration relative to static and fixed predictions](../../results/0015-coherence/coherence.png)

### How much timing survives relative to the paired static orbit?

The [ensemble curves](../../results/0015-coherence/curves.csv) use 250 Myr local regressions. Percentages show the weight staying within ±1/8 cycle after subtracting each paired static phase change. The second estimator uses crossings and radial extrema. Both use the same 512 states within each family.

| Mass family, bar and tilt | Tidal concentration at 250 / 500 Myr | Tidal fraction at 250 / 500 Myr | Orbital concentration at 250 / 500 Myr | Orbital fraction at 250 / 500 Myr |
| --- | ---: | ---: | ---: | ---: |
| Exponential | 0.691 / 0.434 | 18.5% / 7.5% | 0.701 / 0.448 | 1.9% / 8.3% |
| Rounded | 0.635 / 0.411 | 26.0% / 10.7% | 0.724 / 0.475 | 1.1% / 7.5% |
| Smooth | 0.531 / 0.326 | 30.1% / 17.7% | 0.763 / 0.491 | 0.2% / 4.7% |
| Smooth with alternative gas | 0.685 / 0.435 | 29.9% / 9.3% | 0.716 / 0.467 | 2.4% / 8.9% |

At 250 Myr the combined tidal estimates cluster around offsets of −0.24 to −0.16 cycles. The orbital proxies cluster around +0.41 to +0.45 wrapped cycles. High concentration alone would mask this systematic timing error. At 500 Myr median absolute paired tidal offsets reach 0.316–0.359 cycles. The [block results](../../results/0015-coherence/blocks.csv.gz) give retention ranges of 16–34% at 250 Myr and 6–21% at 500 Myr across the sixteen family-by-block samples. None approaches the required 80%.

**The bar alone exposes disagreement between the estimators.** At 500 Myr orbital phase concentration remains 0.978–0.983 and 87–92% of its weight stays within tolerance. Direct tidal concentration is only 0.353–0.594 and 42–48% stays within tolerance. The bar can alter the sampled curvature even if the basic orbit timing changes little. Finite windows can also mix contributions near the weak sideband. These estimates cannot isolate the relative importance of the two effects.

**The assumed tilt history matters.** At 500 Myr the tilt alone gives 8–22% tidal retention. With the bar, reversing the tilt gives 25–32%, fading it gives 14–24%, and using the faster bar gives 10–22%. All remain below threshold. Reversal is a sign and sensitivity control. The observed present rate does not determine the integrated displacement.

![Phase retention by scenario and estimator](../../results/0015-coherence/retention.png)

### The McMillan17 reference

[One reference trajectory per history](../../results/0015-coherence/reference_phases.csv) illustrates the difference between relative height and inertial displacement. In the combined case the measured paired phase moves by −0.289 cycles at 250 Myr and +0.491 wrapped cycles at 500 Myr. The corresponding orbital proxy advances relative to static by −0.592 and −0.318 cycles before wrapping. The first proxy shift wraps to +0.408. A discontinuity at the half-cycle boundary is a plotting convention.

![Reference trajectory and signed phase differences](../../results/0015-coherence/reference.png)

### Robustness and limitations of the phase estimator

- **Static validation.** The worst recovery of archived phase over all primary centres and families is 99.6% within 1/8 cycle. All static pairs pass the paired criterion. All moving histories fail the joint criterion in all four families. See the [decision table](../../results/0015-coherence/decisions.csv).
- **Window and axis.** At 500 Myr switching from the inertial vertical to the disk normal changes combined paired phases by at most 0.043 cycles at the family 95th percentiles. Widening the time window from 250 to 350 Myr changes them by 0.285–0.445 cycles at those percentiles. In the wider window, 4.6–9.3% stay within tolerance. In the bar-only case at 250 Myr widening the window increases the direct retention range from 40–48% to 50–77%. This sensitivity cautions against precise drift estimates.
- **Independent intervals.** Compare phase between [0,250] and [250,500] after subtracting the same static shift. The [past-only comparison](../../results/0015-coherence/intervals.csv) yields combined resultants of 0.219–0.575 and retention of 9.8–20.7%. These are differences between two intervals separated by 250 Myr. They do not measure an instantaneous endpoint at 500 Myr.
- **Weak signals and blending.** In the combined cases at 500 Myr at most 1% of weight is flagged weak. Weighting additionally by the geometric mean of endpoint amplitudes gives concentrations of 0.238–0.432. The whole 500 Myr local model gives median fitted semiamplitudes of 1.67–2.52% of mean compression. Those projections may include power from nearby components. They cannot be interpreted as amplification of an isolated line. The largest design condition number among the 250 Myr fits is 171.
- **Agreement audit.** Only 5.5–9.9% of the combined weight at 250 Myr and 28.9–41.7% at 500 Myr shows agreement of both paired phase estimates within 1/8 cycle. The [supplementary screen](0015-audit-plan.md) retains 55–76% of the weight at 500 Myr. Of that subset only 1.5–7.4% stays within tolerance by the tidal estimator. This subset is conditioned on measured phases and amplitudes and is unsuitable as a primary result.

### Can a moving oscillation centre bias the crossing clock?

Yes. Because of the discrepancy between estimators we added a [post-ensemble control](0015-proxy-plan.md). Hold the vertical sinusoid perfectly stable with 91.39 Myr period and 110.12 pc amplitude. Superpose a 26.57 pc offset oscillating at the present azimuthal frequency. The radial contribution is unchanged and cancels. Vary both initial angles over a 32 by 32 grid. At each lag compare the inferred fourth-harmonic phase with that from the same sinusoid without the offset.

| Proxy | Median spurious shift at 250 Myr | Within tolerance | Median spurious shift at 500 Myr | Within tolerance |
| --- | ---: | ---: | ---: | ---: |
| Plane crossings | 0.169 cycles | 33.8% | 0.004 cycles | 100% |
| Vertical extrema | 0.076 cycles | 100% | 0.002 cycles | 100% |

This [synthetic experiment](../../results/0015-coherence/proxies.json) demonstrates reversible timing error even when the underlying oscillator's phase is unchanged. Fractions describe a deterministic phase grid. The small error at 500 Myr depends on the chosen frequencies. No general recovery time follows.

On the [combined reference trajectory](../../results/0015-coherence/proxy_reference.csv), using vertical extrema instead of plane crossings gives −0.303 cycles at 250 Myr, close to the direct estimate −0.289. At 500 Myr the extrema give −0.174 cycles, differing from the direct estimate by 0.335 wrapped cycles. The original crossings recomputed at 1 Myr cadence agree to 0.00015 cycles. This points to estimator sensitivity beyond numerical error. The extrema test used only the saved reference histories. No estimator was chosen by its agreement with the desired period.

## Numerical validation

[Tests](../../tests/test_moving_galaxy.py) cover synthetic phase sign, separation of detuning and paired drift, missing phases, leakage from included harmonics, finite-difference forces and Hessians, the independent 0009 bar and static 0013 integrator. The 17-state pilot and [51 controls](../../results/0015-coherence/controls.csv) give maximum static energy and constant-bar Jacobi excursions below $2.0\times10^{-6}$ in units of (234 km/s)². The latter uses $E+\Omega L_z$ for lookback velocities. Static fractional angular momentum error stays below $1.3\times10^{-14}$. Energy and this Jacobi integral need not be conserved under the combined history.

Halving the step and doubling the grid resolution on those states change the direct phase advance of the combined runs by at most 0.000183 and 0.000152 cycles respectively. All [18,441 production trajectories](../../results/0015-coherence/metrics.json) remain inside the field domain. The radius ranges from 7.58 to 11.31 kpc and the largest disk-relative height is 275.1 pc or less, even with inertial displacements exceeding 2 kpc over the padded intervals. All phase clocks are bracketed. The audit reconstructs relative heights and disk-normal compression from archived inertial coordinates and tensors, checking all 36,882 endpoint records and each family’s phase summaries.

## Interpretation and next test

[C051–C054](../../FINDINGS.md) record the negative timing result and its limits. The dispersion of plausible static frequencies is sufficient to undermine a common phase prediction. Perturbations also move the estimated phase relative to each model's own static trajectory. Neither estimator reliably isolates a single time-dependent line in all cases. The direct comparison is sensitive to adjacent power and window length. The orbital proxy is sensitive to the moving centre. Consequently we cannot infer a unique physical coherence time, reject all intermittent forcing, or predict a comet or terrestrial response. C041 remains inconclusive.

**0016.** Calibrate recovery of a known weak mixed term in synthetic tides with independently varied bending, bar sidebands, amplitude changes and phase drift. Test phase relative to the forced vertical equilibrium and a joint model of neighbouring spectral terms. Freeze recovery criteria and validate on held-out injections before revisiting the stored trajectories. A successful estimator should distinguish a biased crossing clock from true phase diffusion and quantify when the component is unidentifiable.

## Reproduction and archived data

Use the [root environment](../../README.md) with the dynamics extra, Python 3.14.3 for the archived run and seed 260015. The pilot evaluates the reference and the first draw of every block, consuming random draws in production order. It leaves the archived results unchanged. The full run regenerates the outputs in place.

```sh
python -m experiments.0014-refit.verify
python -m pytest -q -p no:cacheprovider
python -m experiments.0015-coherence.run --pilot
python -m experiments.0015-coherence.run
python -m experiments.0015-coherence.audit
python -m experiments.0015-coherence.proxies
python -m experiments.0015-coherence.audit --verify
```

The [manifest](../../results/0015-coherence/manifest.json) hashes the frozen inputs and integration code, and records the revision at completion. The [audit record](../../results/0015-coherence/audit.json) covers the additional analysis and archived outputs. Elapsed time and commits can change on regeneration. The [compressed endpoint table](../../results/0015-coherence/endpoints.csv.gz) has one row per family, block, draw, proposal, scenario and lag. The same interval summaries recur at both lags. Count each trajectory only once when working with these quantities. Angles are in cycles, heights with suffix pc in parsecs and amplitudes in percent. The [reference series](../../results/0015-coherence/reference.csv.gz) stores 1 Myr samples including padding. Positions are in kpc, Rdot in kpc/Myr, tensor entries and curvatures in Myr⁻², inclination in radians, energy in (km/s)² and lookback angular momentum in kpc km/s. Only the reference has a saved time series. The fitted trajectories can be regenerated from the archived states and perturbation draws.
