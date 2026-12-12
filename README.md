# 26million

Does extinction in the geological record contain a persistent 26–27 million-year component after accounting for dating, sampling, event selection and temporal dependence?

**Current assessment · 12 December 2026 · Inconclusive.** Several historical timing results reproduce. The strongest positive case combines a near-27 Myr feature reported in longer marine genus records with an excess of selected events near a common phase. The records share ages and fossil evidence. The apparent strength changes with chronology, event spacing, influential episodes and which periods or phases were searched. Present evidence does not establish a stable extinction hazard, exclude weak modulation or identify a physical cause.

[Critical review](research/literature.md) · [Claim ledger](FINDINGS.md) · [Research logs](research/logs/INDEX.md) · [Data inventory](research/data_inventory.md) · [Hypotheses](research/hypotheses.md) · [Roadmap](ROADMAP.md) · [Resume](STATE.md)

## What the calculations show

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

## Reproduce from the repository root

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
