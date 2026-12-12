# 26million

**Can astronomical dynamics generate a persistent or intermittent forcing on timescales of tens of millions of years?** This project studies the physics of that question independently of the proposed 26–27 Myr extinction periodicity. The geological record will provide a later observational test. No impact or extinction dates enter the astronomical integrations.

[Research state](STATE.md) · [Mechanisms](MECHANISMS.md) · [Claim ledger](FINDINGS.md) · [Research logs](research/logs/INDEX.md) · [Roadmap](ROADMAP.md) · [Astrophysics review](research/astrophysics.md) · [Bibliography](research/astrophysics.bib)

## Initial astrophysical results · 12 December 2026

Successive Solar plane crossings are too slow in the tested models. **A weaker combination of radial and vertical frequencies can produce a tidal line near 26–27 Myr.** Its period, phase and amplitude vary across plausible orbit and mass assumptions. Whether the actual Galaxy sustains it, how comets respond and whether it has any effect on Earth remain open.

| Investigation | Main result |
| --- | --- |
| [Astronomical scales](research/logs/0006-landscape.md) | The reference local model gives an 83 Myr vertical oscillation and a 41 Myr interval between plane passages. |
| [Density requirements](research/logs/0007-density.md) | A 26–27 Myr gap requires 0.235–0.260 solar masses per cubic parsec in the harmonic calculation. Thin sheets have less effect at finite Solar amplitude than their central density suggests. |
| [Solar orbit ensembles](research/logs/0008-orbits.md) | Median crossing gaps over 500 Myr are 53.92 Myr in MWPotential2014, 46.14 in McMillan17, 47.93 in Cautun20 and 47.06 in the independent smooth model. Each field uses 128 paired draws and a reference trajectory. |
| [Galactic tide](research/logs/0009-tides.md) | The strongest vertical tidal variations track radial motion. A rotating bar modifies weaker components. |
| [Comet response](research/logs/0010-comets.md) | A first-order torque calculation works well for the selected 10,000 au orbit. Its error reaches 15% for the 50,000 au example. Population flux and impact probability are unmeasured. |
| [Frequency mixing](research/logs/0011-sideband.md) | The exploratory combination 4fz − fR gives 26.46 Myr in the McMillan17 reference with amplitude 0.80% of mean vertical compression. Cautun20 gives 27.31 Myr and MWPotential2014 gives 31.17. |
| [Vertical force profiles](research/logs/0012-profile.md) | Holding midplane and integrated vertical curvature fixed, two local profiles at L = 400 pc differ roughly 48-fold in their own sideband amplitudes. The higher harmonics are sensitive to how the model represents the plane. |

![Predicted frequency combinations and nearly circular controls](results/0011-sideband/sidebands.png)

The shaded band is the historical question. The dotted marker is calculated from each orbit. The long static integrations resolve frequencies in the equations. They do not reconstruct the Sun's actual history over billions of years. The frequency combination was investigated after inspecting a model spectrum. No detection in nature or causal explanation is claimed.

## Reproduce the astrophysical work

From the repository root, use Git and Python 3.13 or 3.14. The recorded runs used Python 3.14.3. Create a virtual environment with `python -m venv .venv`, then activate it with `.\.venv\Scripts\Activate.ps1` in PowerShell or `source .venv/bin/activate` in a POSIX shell.

```sh
python -m pip install -e ".[test]"
python experiments/0002-inputs/verify.py
python -m pytest -q -p no:cacheprovider
python -m experiments.0006-timescales.run
python -m experiments.0007-density.run
python -m experiments.0008-galactic-orbits.run
python -m experiments.0009-tides.run
python -m experiments.0010-comet-response.run
python -m experiments.0011-sideband.run
python -m experiments.0012-profile.run
```

The [gravitational field tables](data/processed/galactic/) are included. The verifier checks available inputs and reports missing local historical downloads. No raw fossil data or live network is needed for the astronomical calculations after installation. Results regenerate in place, so use a clean checkout for repeats. Runtime and revision fields change. Compare metrics and numerical errors.

For optional regeneration of the field tables in a separate checkout, install `python -m pip install -e ".[galaxy]"` and run `python -m experiments.0008-galactic-orbits.prepare` before 0008. Galpy 1.12.2 supplies physical potentials and direct force checks. The [Cartesian integrator](src/orbit.py) uses spline derivatives. See [units and provenance](research/data_inventory.md) and [the validation log](research/logs/0008-orbits.md).

## Preserved geological baseline

**The original extinction hypothesis remains inconclusive.** The [critical literature review](research/literature.md), [competing statistical hypotheses](research/hypotheses.md), transcribed data and historical results are preserved. Observation modelling stopped before 0005b. The comparison against geological records is deferred to Stage VI.


| Investigation | Result | Scope |
| --- | --- | --- |
| [1984 family peaks](research/logs/0003-historical.md) | At 26 Myr, residual SDs are 3.85 and 5.65 Myr. The largest circular concentration on the historical integer grid occurs at 26 Myr on Harland and 20 on Odin. | Same 12 peaks. Original stage permutations remain outstanding. |
| [Search sensitivity](research/logs/0003-historical.md) | Under independent uniform ages, Harland circular p changes from .00270 at 26 Myr to .06176 across 12–60 Myr. A 4 Myr minimum gap gives .00643 across that grid. | Conditional simulations with distinct spacing assumptions. |
| [2014 marked intervals](research/logs/0003b-alignment.md) | 10 of 19 lie within ±3 Myr of the published sequence. Fixed-window p ≈ .0036. Allowing the phase to vary gives p ≈ .092 at the same period. | The alternative test does not reconstruct the published phase estimator. |
| [2015 redating](research/logs/0003a-redated.md) | Circular maxima of 25.83 Myr for 37 craters and 26.98 for eight marine episodes. | Peak locations only. Original 1986 dates still needed. |
| [Calibration](research/logs/0004-calibration.md) | A 12-event scan detects and locates an injected 26 Myr signal with .95 fractional amplitude in only 9.23% of simulations. | Even strong modulation may be missed. Clustering can produce large false-positive rates. |
| [Marine records](research/logs/0005-ranges.md) and [observation audit](research/logs/0005a-observation.md) | Range accounting for 34,703 compiled rows and a pilot from 181,440 public marine bivalve observations reveals stage-specific missingness. | Range endings are last records. Measurement and biological loss remain to be separated. |

![Historical period scans on the two published time scales](results/0003-historical-reproduction/search.png)

Ages are Ma before present, increasing into the past. Durations are Myr. Phase φ represents maxima at φ + kP. A reported local p-value, a search-wide simulation, a temporal prediction and an independent replication each answer a different question.


<details>
<summary>Reproduce the earlier historical and fossil investigations</summary>

Use Git and Python 3.13 or 3.14. Runs here used 3.14.3. Create a virtual environment with `python -m venv .venv`. Activate it with `.\.venv\Scripts\Activate.ps1` in PowerShell or `source .venv/bin/activate` in a POSIX shell. The [project file](pyproject.toml) pins direct dependencies. The base tests and following historical and synthetic runs use committed inputs and need no downloads after installation.

```sh
python -m pip install -e ".[test,data]"
python experiments/0002-inputs/verify.py
python -m pytest -q -p no:cacheprovider
python -m experiments.0003-historical-reproduction.run
python -m experiments.0003a-redated-series.run
python -m experiments.0003b-mb2014-event-alignment.run
python -m experiments.0004-calibration.run
```

For the range reconstruction and observation audit, install curl on PATH and retrieve the pinned Sepkoski port. The stage table and frozen PBDB observations are included.

```sh
python experiments/0002-inputs/fetch.py --sepkoski-only
python -m experiments.0005-ranges.run
python -m experiments.0005a-observation.run
```

To rebuild the input inventory, run the following **before** the reconstruction. The fetcher restores the archived public PBDB responses and downloads missing chart and SEP inputs. It refuses changed bytes. The offline verifier lists absent local raw files and checks available inputs against recorded hashes. Strict verification requires all eight raw files.

```sh
python experiments/0002-inputs/fetch.py
python -m experiments.0002-inputs.run
python experiments/0002-inputs/verify.py --require-raw
```

Run scripts regenerate their own results in place, including new timestamps, commit IDs and runtimes. Compare numerical tables and metrics with the committed versions. Use a clean checkout for repeats. Retain old plans and snapshots when changing methods. See the [operating protocol](AGENTS.md), [sources and licenses](research/data_inventory.md) and [bibliography](research/references.bib).

</details>
