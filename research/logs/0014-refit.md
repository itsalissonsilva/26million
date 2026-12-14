# Log 0014 — How tightly does Galactic structure predict the tidal sideband?

- 2026-12-14 UTC · Completed · [0011](0011-sideband.md) to [0013](0013-components.md), C042–C046
- [Plan](0014-plan.md) a6166ef with pre-fit kernel correction in 71043ba · [Supplementary plan](0014-audit-plan.md) 139c898
- [Inputs](../../data/manifests/vertical-refit.json) · [Configuration](../../configs/0014-refit.json) · [Fitting code](../../experiments/0014-refit/fit.py) 71043ba · [Frozen draws](../../results/0014-refit/frozen_draws.csv) and [orbit code](../../experiments/0014-refit/run.py) d5896fc · [Audit](../../experiments/0014-refit/audit.py)

**Result.** All four primary profiles overlap the withheld gravity constraints. Only 24–34% of their respective weighted orbits lie in the historical band. Smooth stellar models assign most of the mixed tidal amplitude to gas. [Jump to the predictions](#predictions).

## Question and design

In 0013 the choice of what to hold fixed when smoothing the stellar layer shifted the period in opposite directions. Here each model must account for the same astronomical measurements. Do the acceptable models concentrate $1/(4f_z-f_R)$ in the historical band? Can they predict the strength of the associated vertical compression?

The strong localization criterion requires at least 90% of each compatible primary ensemble inside 26–27 Myr. A median at or below half of 0.799113% of the mean tide counts as substantial weakening. These are descriptive criteria chosen after the original spectral inspection in 0011. No frequency search, event data, significance inference or model odds. The broad alternative is that observable gravity at several heights can leave the local derivatives and orbital frequencies uncertain.

## Astronomical model

We fit published measurements summarized in the [inventory](../../data/manifests/vertical-refit.json), starting afresh from the physical parameterization. McMillan's original mass chain and the Kuijken–Gilmore 1.1 kpc likelihood are absent. Some underlying tracers, kinematic assumptions and calibrations overlap across studies. The resulting intervals are conditional on the stated error model and priors.

**Stars.** Draw the integrated stellar column from $33.4\pm3$ solar masses per pc² including remnants and substellar mass ([McKee et al. 2015](https://arxiv.org/pdf/1509.05334), Tables 1–3). Give the thick component 10–40% uniformly, an uncertain allocation. [Everall et al.](https://doi.org/10.1093/mnras/stac305) infer exponential tracer heights of 260 and 693 pc with systematic uncertainties of 26 and 121 pc. Use these centres for the mass scale $s=\sqrt{\langle z^2\rangle/2}$, with log scatter 0.25 and 0.30, correlation 0.4, requiring ordered scales. The extra spread allows for number-to-mass conversion. The same scale priors apply to both stellar layers under all three density laws.

| Label | Unit-column profile | Characteristic behaviour |
| --- | --- | --- |
| exp | $E_s=e^{-\lvert z\rvert/s}/(2s)$ | Nonzero one-sided slope |
| core | $(E_b-q^2E_{qb})/(1-q^2)$, $b=s/\sqrt{1+q^2}$, $q=0.2$ | Zero slope with a finite central rounding scale |
| sech | $\mathrm{sech}^2(z/d)/(2d)$, $d=s\sqrt{24}/\pi$ | Smooth at the plane |

**Gas.** The [local census](https://arxiv.org/pdf/1509.05334) gives H I, molecular and ionized columns of $10.9\pm1.6$, $1.0\pm0.3$ and $1.8\pm0.1$ solar masses per pc², including helium and heavy elements. Use positive Gaussian draws. Split H I in proportions 6.21, 2.51 and 2.14 after independent log perturbations of 0.20 and renormalization. The cold and first warm layers have Gaussian factors $\exp[-(z/a)^2]$ with $a=127,318$ pc. Molecular gas uses 105 pc. The second warm and ionized layers are exponentials with 403 and 1590 pc heights. Independently perturb widths by 0.20 in log. These are assumed uncertainties on the adopted laws. The fourth primary fit, **sech_gas**, converts all gas to smooth sech-squared at the corresponding rms heights, with smooth stars. It refits the entire model.

**Radial structure.** Each layer has $\Sigma(R)=\Sigma(R_0)\exp[(R_0-R)/R_d+R_m(1/R_0-1/R)]$. Use the [photometric estimate](https://doi.org/10.3847/0004-637X/831/1/71) for the thin disk length with twice its quoted uncertainty, $2.64\pm0.26$ kpc truncated to 1.9–3.5. The [0013 reference](../../configs/0013-components.json) sets the thick length, gas lengths and central holes, bulge geometry and bulge normalization with 10% scatter. Ionized gas follows the H I radial law by assumption. For an NFW halo with scale uniform on 10–32 kpc, solve its normalization from the residual circular speed squared after baryons. Require local halo density 0.002–0.025 solar masses per pc³. This specifies a distribution in circular speed, with an induced halo prior.

**Kinematics.** Use the [GRAVITY distance](https://doi.org/10.1051/0004-6361/202040208) $8.275\pm0.0342$ kpc, [Sgr A* proper motion](https://doi.org/10.3847/1538-4357/ab76cd) converted to $30.39\pm0.15$ km/s/kpc as in 0008, [Solar peculiar motion](https://arxiv.org/abs/0912.3693) with statistical and systematic errors added in quadrature, and height uniform over 5–25 pc. Set $v_\phi=\Omega_\odot R_0$ and $v_c=v_\phi-V-\epsilon$ with an independent 4 km/s Gaussian streaming allowance. Approximate the [Eilers et al.](https://arxiv.org/abs/1810.09466) large-scale decline $-1.7\pm0.1\pm0.46$ km/s/kpc by the 6–20 kpc secant, adding 1 km/s/kpc discrepancy in quadrature for radial coverage, shape and systematics. The speed normalization is already constrained. A full rotation-curve fit remains desirable.

## Likelihood and external checks

The [Gaia nearby census](https://doi.org/10.3847/1538-4357/adec66) measures a sphere around the Sun. Evaluate
$$
\bar\rho_{100}=A\frac34\int_{-1}^1(1-u^2)\rho_\star(z_\odot+100\,u\,{\rm pc})\,du .
$$
The planned fit used $A=1-1.2/33.4$ to remove brown dwarfs at a constant fraction. A [closer check of §5.3](https://arxiv.org/pdf/2507.06052) during orbit propagation showed that the low-mass integral extends from zero to 0.2 solar masses, into the substellar range. We now prefer **$A=1$**. This amendment was [committed before inspecting orbital results](0014-audit-plan.md). Both conventions and the approximate mass mismatch allowance are retained. Use a split Gaussian penalty centred at 0.040 with lower and upper scales 0.006 and 0.012 solar masses per pc³ and a 0.0015 mismatch in quadrature. Integrate across the plane by split Gauss quadrature. Radial variation within the sphere enters only at second order and is neglected.

Use the [Gaia phase spiral](https://arxiv.org/pdf/2105.14030) after Eq. 30, $\Phi(R_0,400\,{\rm pc})-\Phi(R_0,0)=301.8\pm6.0$ (km/s)² with a 12 (km/s)² floor in quadrature, comparable to the local versus joint shift. For standardized model-minus-measurement residuals $x$ of stellar column, sphere and potential take correlations 0.3 between the first two and 0.2 between the latter two, zero otherwise. These assumptions allow positive shared calibration errors. They cannot reconstruct the survey covariance. Given Gaussian draws for stellar column, use
$$
w\propto \mathbf{1}_{\rm support}
\exp[-(x^\top C^{-1}x-x_1^2+r_{\rm slope}^2)/2].
$$
The subtraction removes the stellar column factor already sampled. The **free** variants omit the potential residual and its correlations. **sech_alt** uses the Chabrier estimate 0.037, the overlapping local spiral estimate $312.9\pm11.2$, a doubled floor of 24 and diagonal errors together. This is a combined sensitivity check, so it cannot isolate the contribution of each change.

Use common scrambled Sobol proposals in 25 dimensions. [Four blocks](../../results/0014-refit/blocks.csv) of 16,384 per fit give [Kish effective sizes](../../results/0014-refit/diagnostics.csv) of 6,068–13,796 and maximum spread of block median potential 1.40 (km/s)². The plan required no doubling. Model predictions are summarized with all weights before drawing 128 stratified samples per block. The same proposals enter several fits. Never pool them as independent evidence.

[Recompute all proposal weights](../../experiments/0014-refit/census.py) with the full mass. The [corrected fits](../../results/0014-refit/census_diagnostics.csv) give effective sizes 6,172–13,661 and maximum block spread of 1.20 (km/s)². The physical fields are unchanged for each proposal. Apply the [new-to-old weight ratio](../../results/0014-refit/census_weights.csv) to the frozen trajectories. The ratios retain effective sizes 501–508 of 512. The [six diagnostic medians](../../results/0014-refit/census_errors.csv) differ from their full-proposal values by at most 3.6% of the corresponding 90% interval width. This meets both reuse criteria. These are importance-sampling diagnostics, with no uncertainty estimate for the original surveys' selection functions.

### What the mass fits actually constrain

The [weighted fits](../../results/0014-refit/census_summaries.csv) give the following medians. Parentheses span the 5th–95th percentiles. The last two columns are force divided by $2\pi G$ at 1.1 kpc and integrated source mass per unit area within ±1 kpc, both in solar masses per pc².

| Stars and gas | Thin $s$ (pc) | Total midplane density (solar masses/pc³) | ΔΦ₄₀₀ ((km/s)²) | Force equivalent | Column |
| --- | ---: | ---: | ---: | ---: | ---: |
| Exponential | 271 (206–352) | 0.1092 (0.0968–0.1246) | 300.6 | 69.4 | 68.5 |
| Rounded | 261 (199–336) | 0.1027 (0.0911–0.1172) | 300.4 | 69.5 | 68.6 |
| Smooth | 227 (176–288) | 0.0967 (0.0856–0.1102) | 298.8 | 70.1 | 69.2 |
| Smooth with gas change | 227 (176–287) | 0.1010 (0.0888–0.1162) | 298.6 | 70.0 | 69.1 |

The [original gravity plot](../../results/0014-refit/gravity.png) shows the pre-correction calculation. For example the original exponential and smooth median densities were 0.1095 and 0.0968. The shift from changing the census convention is small compared with the profile differences.

All [withheld ranges](../../results/0014-refit/census_checks.csv) overlap the planned two-error bands. The force predictions are systematically high relative to [Bovy & Rix](https://arxiv.org/pdf/1309.0809) Eq. 28 at the Sun, 67 with roughly 2.5% formal normalization error, here allowed 5%. The independent observable from [Zhang et al.](https://arxiv.org/abs/1209.0256) is the column $67\pm6$. Both use SEGUE and have dynamical assumptions in common. [Hipparcos](https://doi.org/10.1046/j.1365-8711.2000.02905.x) gives $0.102\pm0.010$ locally and was inspected in 0013. This permissive test excludes no family. No holdout was used to change weights.

Omitting the spiral measurement yields median increments 292.3, 293.0 and 291.3 (km/s)² for exponential, rounded and smooth stars. Their 90% ranges extend roughly from 254–256 to 333–334. Only 35% of the weight falls within two *quoted* errors of the joint estimate. The spiral substantially reduces uncertainty in the integrated potential. Even so, it leaves different plausible densities within a Solar vertical excursion.

## From mass to tide

[The field solver](../../src/vertical_refit.py) reuses the [0013 Poisson expansion](../../src/mcmillan.py) with the galpy 1.12.2 conventions, $G=0.004302$ pc (km/s)² per solar mass. Each of seven layers has its own vertical law. The bulge and spherical halo bring the total to nine. The fit interpolates five linear observables per unit local column in $R_0$, log height and, where variable, radial scale. It evaluates circular speed squared at $R_0$, 6 and 20 kpc, potential difference and vertical force. Direct integration of the source density supplies the column. In [256 direct comparisons](../../results/0014-refit/direct.csv) the maximum discrepancies were 0.0176 km/s, 0.0084 (km/s)² and 0.0040 solar masses per pc², well inside the planned bounds.

Recompute every potential and integrate each orbit independently. The right-handed Galactocentric frame has the Sun on the positive x axis, y along rotation and z north. Positive time runs into the past. Reverse velocities to $(U,-v_\phi,-W)$ and convert km/s to kpc/Myr. Use [velocity Verlet and quintic interpolation](../../src/tidal_components.py) at 0.25 Myr steps, static 4 Gyr diagnostic, and sample $K_i=\partial_z^2\Phi_i$ every Myr in Myr⁻². Fit $f_z,f_R$ from zero crossings and radial extrema. At the **predicted** combination frequency and separately at the fixed reference frequency evaluate the Hann projection with unit-sum weights,
$$
c_i(f)=\frac{2}{\overline K}\sum_j w_j (K_{ij}-\overline K_i)\exp(-2\pi i f t_j).
$$
The total $c$ is measured on the summed potential. Quote $100|c|$ and signed projections $\Re(c_i c^*)/|c|^2$. The fixed projection can be small simply from detuning over a long window. A bin match means $|f-1/26.4611607451|\le1/4000$ Myr⁻¹. It says nothing about the phase of geological events.

## Predictions

**The Galactic fits allow a 26.46 Myr component but do not localize the period there.** Every family generates a nonzero projection at its own combination frequency. The relative contribution from gas and the semiamplitude at that frequency change substantially with the assumed mass profile. A projection alone cannot identify an isolated line in every trajectory.

![Fitted midplane densities and tidal estimates under the full census convention](../../results/0014-refit/census_predictions.png)

[Full-mass predictions](../../results/0014-refit/census_predictions.csv) use 512 trajectories per fit. Parentheses again give 5th–95th percentiles. Amplitude is the percentage of mean vertical compression at each trajectory's own $4f_z-f_R$. Band and bin give the weighted percentages in 26–27 Myr and within one Fourier spacing of the reference, respectively.

| Stars and gas | Period (Myr) | Amplitude (%) | Band | Bin | Median projected gas share |
| --- | ---: | ---: | ---: | ---: | ---: |
| Exponential | 26.59 (24.64–28.62) | 0.709 (0.302–1.608) | 33.8% | 11.3% | 52.4% |
| Rounded | 26.88 (24.85–29.22) | 0.472 (0.170–1.272) | 32.4% | 12.4% | 75.0% |
| Smooth | 27.55 (25.87–29.78) | 0.363 (0.126–1.231) | 24.0% | 6.9% | 97.4% |
| Smooth with gas change | 27.29 (25.55–29.34) | 0.734 (0.260–2.061) | 29.2% | 10.3% | 98.6% |
| Exponential, no spiral | 27.43 (24.38–30.44) | 0.690 (0.312–1.706) | 20.0% | 6.8% | 52.4% |
| Rounded, no spiral | 27.34 (24.54–31.26) | 0.455 (0.182–1.366) | 19.2% | 5.6% | 75.8% |
| Smooth, no spiral | 28.27 (24.95–31.73) | 0.368 (0.119–1.218) | 15.1% | 6.9% | 97.4% |
| Smooth, alternative calibration | 27.78 (25.36–30.27) | 0.401 (0.122–1.310) | 20.8% | 8.7% | 97.6% |

The four primary fits all miss the 90% criterion. Even when the period median falls close to 26.46 Myr, median projections **at that fixed frequency** are only 0.00084–0.00311% of the mean over 4 Gyr. This is the expected distinction between following a moving line across models and holding one Fourier frequency fixed. The [original convention](../../results/0014-refit/predictions.csv) puts 172, 165, 123 and 150 of 512 trajectories in the band in table order. The correction leaves the localization verdict unchanged.

Among the primary fits, only smooth stars with the census gas laws cross the factor-of-two weakening threshold. The corresponding no-spiral fit also crosses it. The alternative calibration falls just above the threshold, well within the variation across sampling blocks. With smooth stars, changing the gas law at matched rms priors and refitting raises the median amplitude by a factor of 2.02. Cold atomic gas alone accounts for median projected shares of 74.8% and 84.5% in those two primary fits. The [individual orbits](../../results/0014-refit/orbits.csv) include nine signed shares and interference. Total power divided by the incoherent sum has primary medians 2.33, 2.33, 1.70 and 1.37. Gas attribution measures curvature on the common orbit. It cannot isolate how each mass shaped the orbit itself.

The [exploratory rank correlations](../../results/0014-refit/associations.csv) use the original equal-weight draws. Across primary families, period anticorrelates with midplane density (Spearman −0.83 to −0.77). Amplitude anticorrelates with cold layer width (−0.71 to −0.49). With exponential stars the amplitude also correlates strongly with the streaming allowance (+0.62). These correlated inputs prevent causal attribution by rank alone.

## Validation, uncertainty and unfavorable results

- **Solar rotation.** Median fitted secants of −0.29 to −0.35 km/s/kpc are flatter than −1.7 in the tracer study. In the [additional checks](../../results/0014-refit/stress.csv) we remove the 1 km/s/kpc floor by a likelihood ratio. For the four primary full-mass samples the effective sizes fall to 137–171. Median slopes move to −1.36 through −1.24. Periods become 26.72, 27.12, 27.81 and 27.58 Myr. Band fractions remain 21–32%. Amplitudes rise to 0.836%, 0.572%, 0.470% and 0.933%. Even the smooth stellar fit now misses the weakening threshold. The precise suppression depends on radial as well as vertical constraints.
- **Frequency resolution.** [Nearest other frequencies](../../results/0014-refit/resolution.csv) use the limited even combinations in the supplementary plan. Four, five, seven and three primary draws have a possible overlap inside two spacings. Excluding them changes primary full-mass medians by less than 0.01 Myr and 0.004 percentage points in amplitude. In the smooth no-spiral fit 56 cases are flagged and the period median falls from 28.27 to 28.02 Myr. No correction for arbitrary high harmonics is implied.
- **Finite sample.** The [four scramble blocks](../../results/0014-refit/census_orbit_blocks.csv) have only 128 trajectories each. Primary block median periods span up to 0.75 Myr and band fractions differ by up to 17.4 percentage points within a model. The largest block occupancy is 42.6%. This limits fine ranking. The localization result is insensitive to these fluctuations. Quoted digits help reproduce the calculation.
- **Numerical checks.** [96 controls](../../results/0014-refit/controls.csv) repeat the first draw in each block. Halving the step changes periods by at most 0.000114 Myr. Doubling grid resolution changes them by less than 0.000006 Myr. Increasing disk expansion order from 30 to 40 with double quadrature changes periods by up to 0.02373 Myr and amplitudes by 0.00948 percentage points. Two bin classifications change under the latter test. No band classifications change. The [run metrics](../../results/0014-refit/metrics.json) give maximum energy drift divided by (234 km/s)² of $2.32\times10^{-6}$ or less, fractional angular momentum drift below $4.1\times10^{-14}$, and complex and power closure errors below $3.5\times10^{-12}$. All trajectories remain within the grid, reaching at most 159 pc in absolute height. Thus the 400 pc gravity measurement integrates over a larger interval than these orbits visit.
- **Corrections.** The first synthetic kernel test exposed a central dip in the planned rounded profile. [The correction](0014-plan.md) preceded production fits. The later IMF accounting adjustment is reported above. Neither correction used orbital periods or geological evidence. [Tests](../../tests/test_vertical_refit.py) check positivity, central slope, moments, survey geometry, halo gradients, omitted-spiral invariance, sampling and a synthetic frequency collision.

## Interpretation and next test

The principal positive result is that a weak combination term survives several mass fits with similar integrated gravity. The data leave a broad range of periods, and resolving the cold gas layer is particularly important for amplitude. These are new local axisymmetric models with inherited structural assumptions. The available summaries limit the fit. Four billion years of static motion provide spectral resolution only. Spatially varying gas, non-axisymmetric structure, tracer disequilibrium, a moving mass plane and unknown covariance can alter the results. No comet delivery or impact modulation has been established. [C047–C050](../../FINDINGS.md) record the scope. C010 and C041 remain open.

**0015.** Starting from these frozen fits, compare paired static and time-dependent integrations over 250 and 500 Myr with externally constrained bar and plane perturbations. Track the relative Sun–plane trajectory and phase dispersion of the mixed term. Separate a loss of phase memory from variation in the present-day frequencies. Retain gas-profile and rotation-slope sensitivities. This determines what temporal signal could be supplied to a comet ensemble.

## Reproduction and archived outputs

Use the [root environment](../../README.md), including the dynamics extra. No network access is needed after installation. Commands run from the repository root. Run the verifier first to examine the committed state. Regeneration replaces local outputs and metadata.

```sh
python -m experiments.0014-refit.verify
python -m pytest -q -p no:cacheprovider
python -m experiments.0014-refit.fit
python -m experiments.0014-refit.census
python -m experiments.0014-refit.run
python -m experiments.0014-refit.audit
python -m experiments.0014-refit.verify
```

The [fit](../../results/0014-refit/fit_manifest.json), [full-mass update](../../results/0014-refit/census_manifest.json), [orbit](../../results/0014-refit/manifest.json) and [audit](../../results/0014-refit/audit_manifest.json) manifests give input hashes, dependencies, revisions, times and commands. Seed 260014 with distinct block and resampling offsets. The run manifest records HEAD at completion. Commits made during the orbit run added independent checks. The frozen orbit code is identical to d5896fc. Last digits and some resampling decisions may depend on numerical libraries. Use the committed draws to reproduce the specific orbits.

The [original fitted summaries](../../results/0014-refit/summaries.csv), [checks](../../results/0014-refit/checks.csv), [resampling diagnostics](../../results/0014-refit/resampling.csv), [orbit blocks](../../results/0014-refit/orbit_blocks.csv) and [figure](../../results/0014-refit/predictions.png) preserve the initially planned substellar subtraction. The [corrected fit blocks](../../results/0014-refit/census_blocks.csv) and [complete output directory](../../results/0014-refit/) retain both analyses. Join rows by fit, block, draw and proposal index. Report each fit separately.
