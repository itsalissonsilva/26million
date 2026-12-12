# Log 0003 — What survives reconstruction of the 1984 test?

- Date (UTC) 2026-12-12 · Status completed for the event-list component
- Depends on [0002](0002-data.md), C001, C002
- Code 39290a5 · [script](../../experiments/0003-historical-reproduction/run.py) · [config](../../configs/0003-historical-reproduction.json) · [plan](0003-plan.md)
- RS1984-T2, both original scales, all 12 rows. [Source and checksum](../../data/manifests/events.json) · [Run manifest](../../results/0003-historical-reproduction/manifest.json)

## Question and method

[Raup & Sepkoski](https://pmc.ncbi.nlm.nih.gov/articles/PMC344925/) assigned family extinction peaks to stage ends. Does their fitted scatter follow from their Table 2? For P in 12, …, 60 Myr we wrap ages onto a circle. Cutting at each ordered phase and unwrapping gives all candidate least-squares means. Select the minimum squared residual, then calculate the sample SD with divisor 11. This removes the original algorithm's unspecified initialization. The SD is invariant to the sign convention. Recorded errors here are observed minus predicted. R is the magnitude of the mean of exp(2πit/P), with maximum at arg(mean) × P/(2π) modulo P. Each event has equal weight.

## Results

| Quantity | Harland | Odin |
| --- | ---: | ---: |
| Published SD at 26 Myr | 3.85 | 5.65 |
| SD from printed ages and predictions (Myr) | 3.8481 | 5.6481 |
| Refit least-squares phase (Ma) | 13.025 | 9.417 |
| Circular R and phase at 26 Myr | .6813 at 12.619 Ma | .4114 at 9.784 Ma |
| Integer P maximizing R | 26 | 20 |
| Integer P minimizing SD/P | 26 | 19 |
| Integer P minimizing raw SD | 14 | 12 |

Both SDs meet the 0.01 Myr criterion. Smaller periods naturally permit smaller absolute residuals. The paper tested fit relative to simulations at each period. SD/P and R are diagnostics added here. All 12 single deletions retain a 26 Myr maximum R on Harland, with R there ranging from .653 to .787. This tests sensitivity to omission with event identities fixed. [Metrics](../../results/0003-historical-reproduction/metrics.json) · [Scan](../../results/0003-historical-reproduction/search.csv) · [Deletion table](../../results/0003-historical-reproduction/influence.csv)

![Historical period scan](../../results/0003-historical-reproduction/search.png)

## Validation and failure modes

Under independent uniform ages on 11.3–253 Ma, conditional on N = 12, 30,000 simulations with seed 260001 give the following plus-one estimates. Intervals quantify simulation error only.

| Harland statistic | Exceedances | p | 95% exact binomial interval |
| --- | ---: | ---: | ---: |
| SD ≤ observed at 26 | 89 | .00300 | .00238–.00365 |
| R ≥ observed at 26 | 80 | .00270 | .00212–.00332 |
| Largest R across 49 periods | 1,852 | .06176 | .05904–.06452 |
| Largest R with 4 Myr minimum gap | 192 | .00643 | .00553–.00737 |

The original fixed-scale local p ≈ .0045 and randomized-duration p < .0001 came from shuffling stage intensities, reselecting peaks and conditioning on their count. Its separate cluster adjustment considered neighboring trials below 30 Myr. We cannot recover that randomization distribution from 12 ages. The local SD comparison here differs by about −.0015 from the paper’s fixed-scale p under a different model. Neither point simulation represents variable stage resolution or endpoints chosen using external evidence. The planned 6.2 Myr stress case excludes the observed 5 Myr pair, hence its output has no inferential standing. The 4 Myr alternative was selected after reading the ages. No Odin window was imputed.

## Interpretation and evidence

C001 reproduced as an arithmetic result. C002 remains reported. C011–C012 record chronology sensitivity and the null-dependent search. A prominent historical concentration survives individual omissions. Its search-wide rarity is sensitive to the process that creates the list. Full-grid tests here cover one statistic, scale and search range. No correction covers every choice made across the literature.

## Reproduction and next question

Run `python -m experiments.0003-historical-reproduction.run` and `python -m pytest -q` from the root using the [project environment](../../pyproject.toml). Recover all 39 historical boundaries and intensity ranks, including tie handling and endpoint rules, to evaluate both shuffles with peak reselection.
