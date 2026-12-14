# Research state · 2026-12-14 UTC

**Active direction** · Astronomy and physical response. [0005b](research/logs/0005b-suspended.md) remains suspended. Keep all geological comparisons deferred to Stage VI. No tuning to event dates.

**Latest result** · [0013](research/logs/0013-components.md), analysis bcf55a9, [outputs](results/0013-components/summary.csv). Thin stars supply 55.66% of the McMillan17 reference sideband and gas 41.77%. Constructive interference boosts line power by a factor of 2.51. For 512 joint draws the median period is 25.78 Myr (23.95–28.18, 5th–95th percentiles), amplitude 0.609% of the mean. Smooth stellar profiles weaken the signal and move its period in opposite directions under different matching choices. C042–C046 describe these tests. C010 and C041 remain inconclusive.

**Resume** · Read [AGENTS.md](AGENTS.md), [roadmap](ROADMAP.md), [claims](FINDINGS.md), [mechanisms](MECHANISMS.md), [0011](research/logs/0011-sideband.md) through [0013](research/logs/0013-components.md) and the [data notes](research/data_inventory.md). In the [root environment](README.md) run

```sh
git status --short --branch
python experiments/0002-inputs/verify.py
python -m pytest -q -p no:cacheprovider
python -m experiments.0013-components.audit
```

**Next · 0014** · Build a joint constraint on the vertical mass profile. Start from the [conditional distributions](results/0013-components/quantiles.csv). Before fitting, commit a plan for independent local density, gas and stellar columns, vertical forces, tracer covariances and non-equilibrium systematics. Check the 400 pc potential discrepancy and test which profiles reproduce withheld observations before computing new tidal predictions.

**Limits** · The archived chain conditions on fixed vertical laws. The alternative profiles lack refits. No live Galactic history, population-level comet response or impact calculation. Static 4 Gyr integrations resolve model frequencies only.
