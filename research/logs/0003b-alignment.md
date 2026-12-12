# Log 0003b — Do the 2014 marked intervals reproduce the claimed alignment?

- Date (UTC) 2026-12-12 · Status completed for Table 1
- Depends on [0002](0002-data.md), C004 and C005
- Code 39290a5 · [plan](0003b-plan.md) · [script](../../experiments/0003b-mb2014-event-alignment/run.py) · [config](../../configs/0003b-mb2014-event-alignment.json)
- MB2014-T1, 25 rows on the authors' GTS2012 assignments. [Input hash](../../data/manifests/events.json) · [manifest](../../results/0003b-mb2014-event-alignment/manifest.json)

## Method and results

At P = 27.16 Myr and phase 9.5 Ma, count absolute nearest residuals ≤3 Myr. The [author manuscript](https://arxiv.org/pdf/1310.4712) gives 10 of 19 within the 470 Myr analysis. A one-sided binomial sum from ten through 19 using the paper's rounded exposure .222 gives **.003606**, rounding to .004 as in the [published abstract](https://doi.org/10.1666/13047). The manuscript also mentions .009 for this proportion in its discussion. That value is unresolved. Our calculation uses a fixed period, phase and independent ages with uniform exposure.

| Selection | Hits | Exact exposure under continuous uniform ages | Binomial p |
| --- | ---: | ---: | ---: |
| Post-Cambrian, 0–470 Ma | 10/19 | .22081 | .00346 |
| Include Cambrian, assumed 0–541 Ma | 11/25 | .22181 | .01240 |
| Omit six Big Five rows | 5/13 | .22081 | .13876 |

[Metrics](../../results/0003b-mb2014-event-alignment/metrics.json) · [Individual residuals](../../results/0003b-mb2014-event-alignment/alignment.csv) · [Scan](../../results/0003b-mb2014-event-alignment/search.csv)

![GTS2012 alignment](../../results/0003b-mb2014-event-alignment/alignment.png)

## Validation and failure modes

With phase free, scan circular arcs of width 6 Myr starting at every folded age. The best count is still ten. Across 30,000 uniform sets (seed 270014), 2,770 reach ten, giving plus-one p = .09236 (95% Monte Carlo interval .08908–.09567). For an exploratory search over 12–60 Myr by ones plus 27.16, rank counts by (hits − nq)/√(nq(1−q)), q = 6/P. The maximum score 3.569 occurs at 54 Myr. Repeating both choices on each draw gives p = .73788 (.73285–.74284). The score is a ranking device. Simulation calibrates its distribution.

## Interpretation and evidence

C005 reproduces the arithmetic. C014 captures selection sensitivity. The fitted-window diagnostics answer different questions from the original spectral phase estimate. They cannot stand in for regenerating that estimate, event selection and correlated dating from the original full series. The exclusion exercise loses sample size and removes five of ten hits. Two neighboring Ordovician events belong to one of the Big Five. Independence remains unresolved. C004, the separate full-series claim, stays literature-reported.

## Reproduction and next question

Run `python -m experiments.0003b-mb2014-event-alignment.run` using the [project environment](../../pyproject.toml). Can a frozen spectral phase predict maxima in intervals omitted during both peak identification and phase estimation?
