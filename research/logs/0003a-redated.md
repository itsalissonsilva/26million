# Log 0003a — Can we recover the 1986 result or its published redating?

- Date (UTC) 2026-12-12 · Status completed for 2015 peak locations, blocked for original 1986 processing
- Depends on C003, C008 and [0003](0003-historical.md)
- Code d7c090f · [plan](0003a-plan.md) · [script](../../experiments/0003a-redated-series/run.py) · [config and checksum](../../configs/0003a-redated-series.json)
- [RC2015-T1 and T2](../../data/processed/rc2015-events.csv) · [manifest](../../results/0003a-redated-series/manifest.json)

## Method and result

The [1986 abstract](https://pubmed.ncbi.nlm.nih.gov/11542060/) specifies eight family episodes and four well-dated cases. Searches by title, pages, DOI and archive returned abstracts and discussions. The [2015 paper](https://doi.org/10.1093/mnras/stv2088) gives a later eight-event chronology. We tested that specific paper's peak locations separately from the earlier claim. Scan equally weighted R over 10–50 Myr on a 0.01 Myr grid. Each nearest local maximum also wins the full scan.

| Sample | Peak period (Myr) | R | Phase at published P (Ma) | Published period and phase |
| --- | ---: | ---: | ---: | --- |
| 37 impacts | 25.83 | .3521 | 16.01 | 25.8 ± .6, 16 ± 1.3 |
| 8 marine episodes | 26.98 | .7735 | 11.83 | 27.0 ± .7, 11.8 ± 1.0 |
| All 10 marine rows | 26.83 | .6788 | 10.56 | Sensitivity only |

[Metrics](../../results/0003a-redated-series/metrics.json) · [Numerical spectra](../../results/0003a-redated-series/spectra.csv)

![Circular spectra](../../results/0003a-redated-series/spectra.png)

## Validation, interpretation and evidence

Both maxima are within published uncertainties. Grid resolution describes the calculation. The authors' uncertainty estimates and gamma-gap significance calculations require separate tests. The sites include clustered dates. [Meier & Holm-Alwmark](https://doi.org/10.1093/mnras/stx211) show that updating impact ages and retaining clustering changes the inference. The fitted phases differ, so common forcing requires an independently justified lag and coherence test. C013 reproduced for locations. C003 and C008 retain their original scope.

## Reproduction and next question

Run `python -m experiments.0003a-redated-series.run` in the [project environment](../../pyproject.toml). Obtain a verified 1986 Science pp. 833–836 table or source archive to identify original event ages and selection decisions.
