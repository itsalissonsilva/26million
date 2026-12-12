# Log 0006 — Which astronomical timescales are physical candidates?

- Date (UTC) 2026-12-12 · Status completed for initial review
- Depends on [redirection](../../AGENTS.md) and [0005b suspension](0005b-suspended.md)
- Code a487d8e · [plan](0006-plan.md) · [script](../../experiments/0006-timescales/run.py) · [config](../../configs/0006-timescales.json) · [manifest](../../results/0006-timescales/manifest.json)

## Question, evidence and search

Which processes have a defined frequency, amplitude and route to Earth? See the [critical inventory](../astrophysics.md) and [bibliographic records](../astrophysics.bib). Targeted searches through 12 December 2026 used arXiv, journals, ADS-indexed results, web searches, galpy documentation and Crossref DOI metadata. Queries combined Gaia DR3 and DR4 with local density, vertical waves, solar motion, rotation curve, dark disk and pattern speeds. Other searches covered Galactic comet tide, stellar injection and loss cone, companion coherence and WISE, secular resonances and chaos, cosmic rays, nearby supernovae and gamma bursts. Included primary dynamics, recent constraints, counterexamples and observationally testable pathways. Evidence depth varies from article abstracts for most measurements to inspected equations for the thin disk and source implementations for galpy. The retrieved quantitative priors rely on DR3, earlier Gaia analyses and non-Gaia astrometry. No verified DR4 replacement is used. This is a targeted map, with preprints linked explicitly and no exhaustive coverage claim. Crossref metadata for 18 articles were checked and the missing Tremaine authorship and Luhman issue year reconciled with article records.

## Model and calculation

Local example R = 8.23 kpc, circular speed 234 km/s, slope −2 km/s/kpc and density .10 solar masses per cubic parsec. Use Ω = v/R, κ² = 2Ω(Ω + dv/dR), periods 2π/ω, and relative pattern spacing 2π/(m|Ω−Ωp|). The vertical calculation is derived in [0007](0007-density.md). Use Kepler's P² = a³ in years and au for one solar mass. In a circular rotating frame use the local Jacobi scale [GM/(4Ω²−κ²)]^(1/3). The companion calculation inverts the question. It does not predict a companion. Cloud and flyby durations use length/speed.

## Results, validation and interpretation

[Table](../../results/0006-timescales/scales.csv) · [Metrics](../../results/0006-timescales/metrics.json). The local circular, radial and vertical periods are 216.1, 158.5 and 82.7 Myr. Passage spacing is 41.35 Myr. The 28.2 km/s/kpc pattern example gives a formal 6.6 Gyr beat because of near-corotation. The small denominator makes that estimate especially unstable. Do not assume the pattern survives. Out-of-range controls are retained. The physical examples in the [mechanism register](../../MECHANISMS.md) parameterize uncertainty through scenarios. These numbers do not have a common statistical uncertainty.

![Timescales and delays](../../results/0006-timescales/scales.png)

[Tests](../../tests/test_galactic.py) check conversion, Kepler scaling and the vertical half-period convention. C027 and C028. Deterministic calculations, no seed, date fitting, or search significance. Run `python -m experiments.0006-timescales.run` from the [root](../../README.md). Next, how much gravitating material could yield genuinely fast plane passages?
