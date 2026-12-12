# Log 0011 — A weak combination frequency near 26 Myr

- Date (UTC) 2026-12-12 · Status completed, exploratory
- Depends on [0008](0008-orbits.md) and [0009](0009-tides.md), M01 and M11
- Run b2cc078 · [plan](0011-plan.md) · [config](../../configs/0011-sideband.json) · [script](../../experiments/0011-sideband/run.py) · [manifest](../../results/0011-sideband/manifest.json)

## Question and motivation

A small feature of the McMillan17 vertical tide in 0009 suggested a combination of its fourth vertical harmonic and radial motion. This was **selected after inspecting a model spectrum**. The test is a physical diagnostic. It has no discovery p-value or claim to priority. The mass models and stellar constraints are in the [review](../astrophysics.md).

## Mechanism and method

An even function of height evaluated on nearly sinusoidal motion can contain $\cos 4\theta_z$. A dependence of amplitude on radius generates $\cos 4\theta_z\cos\theta_R$ with frequencies $4f_z\pm f_R$. Phase modulation also generates sidebands, potentially of different amplitudes. Here f denotes cycles/Myr. Neither a new force nor a resonant energy exchange is required.

Extend the autonomous equations to 4 Gyr for line resolution only. Fit crossing times and radial turning times linearly against ordinal number. Each slope is half the corresponding period. Predict the sidebands using **only** those rates. Compare with Hann peaks within two Fourier spacings and phase between the two 2 Gyr halves. The circular-start control replaces U by zero and sets the azimuthal velocity to the local plane circular speed. A second control holds R fixed at the trajectory mean only while evaluating curvature. It preserves the measured z(t). Use the original 1 Gyr ensemble periods for a separate approximate spread calculation.

## Results

| Static reference | Predicted lower sideband (Myr) | Closest peak (Myr) | Amplitude / mean | Circular-start amplitude at its own sideband | 1 Gyr predicted periods in 26–27 |
| --- | ---: | ---: | ---: | ---: | ---: |
| MWPotential2014 | 31.170 | 31.171 | .323% | .00093% | 0/128 |
| McMillan17 | 26.461 | 26.458 | .799% | .00362% | 77/128 |
| Cautun20 | 27.311 | 27.312 | .972% | .00373% | 21/128 |
| Smooth | 26.973 | 26.970 | .0205% | .000088% | 28/128 |

For McMillan17 the vertical and radial periods are 91.391 and 167.316 Myr. The carrier is at 22.848 Myr and the upper sideband at 20.103 Myr. The lower peak differs from the prediction by .019 Fourier spacings. Phase shifts by .0055 cycles between halves in the static calculation. This level of decimal precision checks the numerical equations only. The 1 Gyr ensemble 5th–95th percentiles for the predicted lower period are 25.61–27.60 Myr for McMillan17, 26.49–28.38 for Cautun20, 30.01–32.77 for MWPotential2014 and 24.30–31.53 for the smooth model. Counts refer to frequencies inferred from motion. They are not counts of detectable peaks.

[Diagnostics and controls](../../results/0011-sideband/diagnostics.csv) · [Ensemble](../../results/0011-sideband/ensemble.csv) · [Metrics](../../results/0011-sideband/metrics.json)

![Lower sideband and orbital control](../../results/0011-sideband/sidebands.png)

## Validation, interpretation and next question

Halving the step changes predicted periods by less than .000031 Myr. A [synthetic product](../../tests/test_sideband.py) recovers both known sidebands. Reducing radial motion suppresses the lower term in every field, but changes guiding radii too. Holding only the curvature evaluation radius fixed **increases** the McMillan17 fraction from .799% to 1.149%. Radial dependence of the evaluated force alone cannot account for it. Vertical motion already carries the modulation. Static fields can support coherent lines for arbitrarily long numerical integrations even when the actual Galaxy evolves. The result is model dependent, and the astronomical initial conditions were never adjusted to geological dates.

C037–C038. An ordinary Galactic frequency combination can land in the band. The large variation in strength motivates [0012](0012-profile.md). Run `python -m experiments.0011-sideband.run` from the [root](../../README.md) with the saved 0008 ensemble. No new random draws.
