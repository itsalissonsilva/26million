# Research state · 2026-12-14 UTC

**Active direction** · Astronomy and physical response. [0005b](research/logs/0005b-suspended.md) remains suspended. Keep all geological comparisons deferred to Stage VI. No tuning to event dates.

**Latest result** · [0014](research/logs/0014-refit.md), [outputs at 9c53906](results/0014-refit/census_predictions.csv). Four primary mass fits overlap all withheld gravity checks. Only 24–34% of each model’s weight falls in 26–27 Myr. With smooth stars, two gas laws give median amplitudes of 0.363% and 0.734% of mean compression. The reference 26.46 Myr remains possible. C047–C050 record the tests. C010 and C041 remain inconclusive.

**Resume** · Read [AGENTS.md](AGENTS.md), [roadmap](ROADMAP.md), [claims](FINDINGS.md), [mechanisms](MECHANISMS.md), [0009](research/logs/0009-tides.md), [0013](research/logs/0013-components.md), [0014](research/logs/0014-refit.md) and the [data notes](research/data_inventory.md). In the [root environment](README.md) run

```sh
git status --short --branch
python experiments/0002-inputs/verify.py
python -m pytest -q -p no:cacheprovider
python -m experiments.0014-refit.verify
```

**Next · 0015** · Commit the phase-coherence protocol and external perturbation constraints. Pair static controls with a rotating bar and displaced plane over 250 and 500 Myr. Start from [frozen draws](results/0014-refit/frozen_draws.csv) with the [full-mass ratios](results/0014-refit/census_weights.csv) applied once per family. Never select by period.

**Limits** · Conditional summary fits with assumed profile and covariance priors. The fitted rotation curves are shallow and cold gas structure is uncertain. Static 4 Gyr runs resolve model frequencies only. No population-level comet response or terrestrial impact prediction.
