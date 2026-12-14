# Research state · 2026-12-14 UTC

**Active direction** · Astronomy and physical response. [0005b](research/logs/0005b-suspended.md) remains suspended. Keep all geological comparisons deferred to Stage VI. No tuning to event dates.

**Latest result** · [0015](research/logs/0015-coherence.md), [18,441 trajectories](results/0015-coherence/metrics.json). With bar and tilt, 18–30% of the weight stays within 1/8 cycle of the matched static tidal prediction at 250 Myr and 8–18% at 500 Myr. Even static frequency uncertainty erases most common phase alignment. A [moving-centre control](results/0015-coherence/proxies.json) reveals crossing bias. Physical coherence time remains unresolved. See C051–C054. C010 and C041 remain inconclusive.

**Resume** · Read [AGENTS.md](AGENTS.md), [roadmap](ROADMAP.md), [claims](FINDINGS.md), [mechanisms](MECHANISMS.md), [0014](research/logs/0014-refit.md), [0015](research/logs/0015-coherence.md) and the [data notes](research/data_inventory.md). In the [root environment](README.md) run

```sh
git status --short --branch
python experiments/0002-inputs/verify.py
python -m pytest -q -p no:cacheprovider
python -m experiments.0014-refit.verify
python -m experiments.0015-coherence.audit --verify
```

**Next · 0016** · Freeze synthetic phase-recovery tests before computing new fits. Start from [known-phase controls](experiments/0015-coherence/proxies.py) and [the reference histories](results/0015-coherence/reference.csv.gz). Vary nearby spectral lines, motion of the forced equilibrium and genuine phase changes independently. Reserve held-out injections for validation.

**Limits** · Prescribed histories with a rigid tilt and an exterior bar. Unknown cold gas structure, spiral transients and variable local bending. No calibrated isolation of a drifting weak line, population comet response or impact prediction.
