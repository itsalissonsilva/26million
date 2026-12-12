# Log 0005 — What information is in marine range endings?

- Date (UTC) 2026-12-12 · Status completed for the descriptive pilot
- Depends on [0002](0002-data.md), [0004](0004-calibration.md), Hobs
- Code f22f83b · [plan](0005-plan.md) · [script](../../experiments/0005-ranges/run.py) · [estimators](../../src/ranges.py) · [config](../../configs/0005-ranges.json)
- SEP, ICS 2026/06 and PBDB Bivalvia 2026-12-12 · [provenance](../data_inventory.md) · [run hashes](../../results/0005-ranges/manifest.json)

## Question and method

Does a range-through estimate agree across two chronology screens and two compilations? This is a deterministic count with no period test. Count genera first seen in an older stage and last seen here or later as entrants N. Of these, d end in the current stage. Report q = d/N and a constant-hazard equivalent −log(1−q)/duration where finite. Record first appearances, singletons and range-through richness separately. Censor endings at and after the last occupied stage. At a left-truncated start the PBDB entrant denominator is zero. Exact binomial 95% intervals describe the scale of counting variation under independent, exchangeable entrants with the recorded ranges taken as given.

SEP inclusive uses the outer stages of the translated range. SEP strict requires literal raw first and last codes mapping to one matching stage each, allowing Recent survivors. Retain only ordered mapped ranges and identifiable, nonduplicated four-field keys. Compare inclusive SEP Bivalvia with PBDB genus strings from positive-width occurrences wholly contained in one complete stage younger than 260 Ma. Do not assign point dates or assume a last sighting is an extinction.

## Results

Of 35,826 compiled rows, 34,703 pass the inclusive and 23,433 the strict screen. Exclusion flags overlap (38 duplicate-key rows, 29 unresolved labels, 1,066 age failures). PBDB contributes 138,376 eligible records after 38,963 fail containment or window criteria and 4,101 more lack a genus. Of 2,750 PBDB and 2,390 overlapping SEP bivalve genus names, 1,406 strings occur in both. Name overlap alone does not identify shared fossils or resolve synonyms.

| Stage and sample | d / N | q (conditional 95% interval) |
| --- | ---: | ---: |
| Maastrichtian, SEP inclusive | 1,446 / 2,877 | .503 (.484–.521) |
| Maastrichtian, SEP strict | 851 / 1,802 | .472 (.449–.496) |
| Maastrichtian, SEP bivalves | 295 / 432 | .683 (.637–.727) |
| Maastrichtian, PBDB bivalves | 179 / 502 | .357 (.315–.400) |
| Changhsingian, SEP inclusive | 509 / 778 | .654 (.620–.688) |
| Changhsingian, SEP strict | 0 / 156 | .000 (.000–.023) |

[All stages, exposures and uncertainty](../../results/0005-ranges/intervals.csv) · [Exclusion counts](../../results/0005-ranges/metrics.json)

![Stage-integrated endings and collection counts](../../results/0005-ranges/ranges.png)

## Validation and failure modes

[Tests](../../tests/test_ranges.py) check risk before entry, single-stage records, censoring and containment. The source files agree in taxonomic order. Stage labels use one documented alias for Late Pleistocene. The strict screen can make an end structurally impossible. Broad codes in the inclusive screen can pile up at the last permissible stage. The Aquitanian has no eligible PBDB occurrences despite 627 inferred range-through genera. Do not interpret zero endings there as zero extinction risk.

## Interpretation and evidence

C017–C019. These are descriptive fractions in selected data. Missing late occurrences can move observed losses earlier (Signor–Lipps effect). Taxonomic revision, coverage, shared material, duration, chronology and correlated shocks remain uncontrolled. The two samples lack the independence needed for a two-sample significance test. Do not use either q series as biological truth or fit a clock to the raw zeros.

## Reproduction and next question

With [project dependencies](../../pyproject.toml), run `python experiments/0002-inputs/fetch.py --sepkoski-only` then `python -m experiments.0005-ranges.run`. Which stages have structural zeros, and how often are genera missing within their observed ranges? See [0005a](0005a-observation.md).
