# 0014 supplementary checks

2026-12-14 UTC · After [freezing fits](https://github.com/itsalissonsilva/26million/commit/d5896fc) and starting orbit propagation, before inspecting orbital results. Exploratory diagnostics, additional to [the primary plan](0014-plan.md). Keep all primary fits and criteria unchanged.

The fitted median 6–20 kpc secants are much flatter than the published tracer slope. Quantify this by removing the 1 km/s/kpc discrepancy floor in a sensitivity calculation. Reweight the already drawn orbits by the ratio of Gaussian slope penalties, using only 0.1 statistical and 0.46 systematic errors in quadrature. Report effective size, period, amplitude and band occupancy. Treat effective sizes below 100 per model as especially unreliable. The restricted secant is a deliberate stress test because the published slope estimator covers other radii.

As a resolution diagnostic flag other low-order even combinations within two Fourier spacings of the lower sideband. Use absolute frequencies with vertical multiplier 0, 2, 4 or 6 and signed radial multiplier from −4 to 4. Exclude the target identity and zero frequency. Keep all cases and separately describe the unflagged subset. A possible overlap does not imply a strong contaminating line.

Check the resampled distributions against the weighted fitted summaries. Compare sampling and solver variation to model uncertainty. Record the scope of each diagnostic. No new astronomical or geological measurements enter the calculation.
