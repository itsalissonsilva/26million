# Log 0004 — Can a twelve-event period search separate forcing from selection?

- Date (UTC) 2026-12-12 · Status completed for the event-search benchmark
- Depends on [0003](0003-historical.md), [0002](0002-data.md), C012
- Code f22f83b · [plan](0004-plan.md) · [script](../../experiments/0004-calibration/run.py) · [config](../../configs/0004-calibration.json)
- [ICS 2026/06](../../data/processed/ics-2026-06.csv) stage ends in 11.3–253 Ma · [hashes and runtime](../../results/0004-calibration/manifest.json)

## Question and test

How often does the same global threshold reject H0a, H0b, H0c and Hobs, and can it recover injected modulation? This is a prespecified simulation stress test. No empirical period was tested. Scan 181 frequencies from .01 to .1 cycles/Myr by .0005. The window contains about 2.4 to 24 cycles. At the short end some stages cannot resolve a cycle. This grid differs deliberately from the historical integer-period scan.

## Method

Seed 260004. Take the upper empirical 95th percentile of maximum circular R from 10,000 sets of 12 independent uniform ages. Hold that threshold fixed and count strict exceedances in 11 independent batches of 10,000 retained sets apiece. Repeat the entire grid search each time. Use exact binomial 95% intervals conditional on the calibration sample. The planned debugging range for a fresh uniform batch was 4–6%.

The trend density decreases exponentially with age on a 100 Myr scale. Cluster centers are uniform with three ages per center drawn from a truncated Gaussian of SD 3 Myr. The spacing control samples ordered uniform ages on a shortened window then adds a 4 Myr gap between neighbors. Both stage models draw Poisson counts with mean 5 × duration × exp(0.6z) times effort, with standard normal z by stage. Select strict neighboring maxima including one-sided endpoints, retaining realizations with 12 peaks. In the second model z follows AR(1) with coefficient .65, effort declines with age on a 200 Myr scale, and each realization has one smooth half-sine age shift of amplitude uniform over ±2 Myr. No detrending or trend estimation enters this statistic.

Inject a density proportional to 1 + a cos(2π(t−φ)/P) with uniform phase per set. Perturb individual event ages with a window-truncated normal in one case, shift the older half by a quarter-cycle in another. Recovery requires the maximizing period within 5% of P.

## Results

The uniform critical R was **.72912**. The independent uniform check passed. The same threshold behaved very differently under other designs.

| Generator | Above threshold, % (95% simulation interval) | Above threshold and period recovered, % |
| --- | ---: | ---: |
| Uniform | 4.77 (4.36–5.21) | — |
| Observation trend | 5.31 (4.88–5.77) | — |
| Four clusters | 77.90 (77.07–78.71) | — |
| Minimum spacing | 0.65 (0.50–0.83) | — |
| Stage peaks | 3.34 (3.00–3.71) | — |
| Correlated stages, trend, age shift | 2.54 (2.24–2.87) | — |
| 26 Myr, a = .50 | 6.26 (5.79–6.75) | 1.24 |
| 26 Myr, a = .95 | 14.39 (13.71–15.09) | 9.23 |
| 40 Myr, a = .95 | 14.82 (14.13–15.53) | 8.52 |
| 26 Myr, a = .95, SD 3 Myr | 8.97 (8.42–9.55) | 3.91 |
| 26 Myr, a = .95, phase step | 13.18 (12.52–13.86) | 4.17 |

[Metrics](../../results/0004-calibration/metrics.json) · [All rates, intervals, medians and selection yields](../../results/0004-calibration/calibration.csv)

![Simulated exceedance frequencies](../../results/0004-calibration/calibration.png)

## Validation and failure modes

The two stage samplers retained about 11.5% and 24.2% of draws before trimming to budget. Conditioning is consequential. An initial integer-array error when padding the endpoints stopped execution. The fix converts counts before padding and was checked with [synthetic cases](../../tests/test_calibration.py). The full run restarted from the prescribed seed. With a = .95 at 26 Myr, 42.19% of winners fell near the truth but only 9.23% (8.67–9.81%) also exceeded threshold. Uncertainty in the calibration quantile and geological model is additional.

## Interpretation and evidence

C015–C016. Extreme clustering is a constructed counterexample, with no estimate here of its prevalence in extinction history. Selection can also suppress apparent significance. The simple search has poor power even under strong event-density modulation. These simulations neither establish a false-positive probability for the published studies nor exclude a weak signal. Modern stages differ from Harland ranks, age shifts are illustrative and the injections bypass fossil recovery. An interval-hazard analysis needs its own calibration.

## Reproduction and next question

Run `python -m experiments.0004-calibration.run` using [pyproject.toml](../../pyproject.toml). Which observation models can reproduce the stage-by-stage gaps and last appearances in [0005](0005-ranges.md)?
