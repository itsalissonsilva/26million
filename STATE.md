# Research state · 2026-12-12 UTC

**Active direction** · Independent astronomical dynamics and physical response. [0005b](research/logs/0005b-suspended.md) is suspended. Preserve the geological baseline. No event dates or phase fitting before Stage VI.

**Last verified investigation** · [0012](research/logs/0012-profile.md), run code 8b9ab4b. [0008](research/logs/0008-orbits.md) found no 26–27 Myr crossings in the paired ensembles. [0011](research/logs/0011-sideband.md) identified a weak 4fz − fR tidal line at 26.46 Myr in the McMillan17 reference. Its strength is highly profile sensitive. [0010](research/logs/0010-comets.md) measured a single-orbit response only. C010 and C041 remain inconclusive.

**Resume** · Read [AGENTS.md](AGENTS.md), [ROADMAP.md](ROADMAP.md), [FINDINGS.md](FINDINGS.md), [MECHANISMS.md](MECHANISMS.md) and [0009](research/logs/0009-tides.md) through [0012](research/logs/0012-profile.md). With the [root environment](README.md) run

```sh
git status --short --branch
python experiments/0002-inputs/verify.py
python -m pytest -q -p no:cacheprovider
```

**Next · 0013** · Which stellar and gas profiles near the midplane are compatible with independent force measurements, and do they retain M11? Before fitting, freeze source measurements, likelihood, profile families, controls, and orbital diagnostics in a new numbered plan. Start from [the 0012 comparison](results/0012-profile/profiles.csv). Check local columns and Kz over the actual Solar height range, then assess the sideband without selecting models by its period.

**Open limitations** · No joint Galactic posterior, live disk history, population-level injection or impact calculation. Static 4 Gyr runs resolve mathematical frequencies only. Historical input gaps are preserved in [the inventory](research/data_inventory.md).
