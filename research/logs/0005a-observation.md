# Log 0005a — When does a data rule create a zero?

- Date (UTC) 2026-12-12 · Status completed
- Depends on [0005](0005-ranges.md), C017–C019, Hobs
- Code 2cdffc9 · [plan](0005a-plan.md) · [script](../../experiments/0005a-observation/run.py) · [functions](../../src/observation.py) · [config](../../configs/0005a-observation.json)
- Same PBDB and ICS snapshots as 0005 and the 302-code SEP crosswalk · [input hashes](../../results/0005a-observation/manifest.json)

## Question and method

Can missing observations and age translation explain unexpected zeros? This exploratory audit was motivated by two extreme rows in 0005. Count all ICS stages with no literal, single-stage SEP translation. Separately, for each PBDB stage, condition on a genus name being present in some earlier and some later stage. Compare to conditioning on both immediate neighbors. Pool over eligible genus–stage pairs and resample entire genus histories with replacement (seed 260051, 2,000 draws, percentile 95% intervals). Keep the pilot’s containment rule fixed. Recalculate ranges in a separate scenario using the [printed chart](https://stratigraphy.org/ICSchart/ChronostratChart2026-06.pdf) at the one discordant boundary. No search or significance test.

## Results

Thirteen of 102 stages lack a literal one-stage code. They contain 1,078 of 17,737 uncensored inclusive entrant endings (6.08%). The Changhsingian is one of these. Its 509 inclusive endings and zero strict endings reflect the mapping rules. Neither resolves individual losses to that stage.

| PBDB conditioning | Recorded / eligible | Fraction (bootstrap interval) |
| --- | ---: | ---: |
| Any earlier and later stage | 9,035 / 19,009 | .475 (.457–.493) |
| Same, sampled focal stages only | 9,035 / 18,382 | .492 (.473–.510) |
| Both immediate neighbors | 4,864 / 6,338 | .767 (.751–.782) |
| Same, sampled focal stages only | 4,864 / 6,107 | .796 (.781–.811) |

Changing the Aquitanian base from 23.03 Ma in the graph to 23.04 Ma as printed admits **610 records from 87 collections**. This adds eight names and changes the first stage for 32 and last stage for eight of the previously included names. Observed entrant endings change from 0/627 to 8/635. A 0.01 Myr discrepancy affects a whole bin because many published ranges share a boundary.

[Code availability by stage](../../results/0005a-observation/resolution.csv) · [Baseline and alternative counts](../../results/0005a-observation/audit.csv) · [Bootstrap and sensitivity metrics](../../results/0005a-observation/metrics.json)

![Within-range occurrences and sensitivity to boundary choice](../../results/0005a-observation/audit.png)

## Validation and failure modes

Recomputed every baseline risk, first-record, entrant-ending, richness, collection and occurrence count and required exact equality to 0005. Verified no strict entrant endings at stages without a code. A [toy test](../../tests/test_observation.py) distinguishes multi-stage holes from adjacent-stage gaps. A blank bracket statistic for the alternative calibration means it was outside that calculation. Empty denominators are undefined.

## Interpretation and evidence

C020–C022. Structured observation gaps exist under these screens. The gap fractions depend on duration, survival, record density, naming and geographic coverage. Adjacent-stage conditioning selects well-observed organisms. A genus bootstrap cannot capture shared collection or age uncertainty. None of these rates is an unconditional detection probability. The effect on an extinction spectrum remains unknown.

## Reproduction and next question

With the [root environment](../../pyproject.toml) and committed results, run `python experiments/0002-inputs/fetch.py --sepkoski-only` then `python -m experiments.0005a-observation.run`. Can a model trained without a given stage predict how many of the genera bracketing it reappear, including at stages with abrupt changes in effort?
