# 26million

Do extinction rates peak roughly every **26–27 million years (Myr)**? David M. Raup and J. John “Jack” Sepkoski Jr. brought this question to prominence in [*Periodicity of extinctions in the geologic past* (1984)](https://doi.org/10.1073/pnas.81.3.801). They identified 12 peaks in marine family extinction over 250 Myr and reported a statistically significant period near 26 Myr.

[Their 1986 study](https://pubmed.ncbi.nlm.nih.gov/11542060/) extended the analysis to genera. Using updated marine genus records and the 2012 geological timescale, [Melott & Bambach (2014)](https://doi.org/10.1666/13047) reported a 27 Myr component in extinction intensity. [Rampino & Caldeira (2015)](https://doi.org/10.1093/mnras/stv2088) found spectral peaks at 25.8 Myr for 37 terrestrial impact craters and 27.0 Myr for eight redated marine extinction episodes.

Statistical significance depends on the chronology and the model of chance variation. [Hoffman (1985)](https://doi.org/10.1038/315659a0) showed that the original result depended on event definitions and geological dating. [Meier & Holm-Alwmark (2017)](https://doi.org/10.1093/mnras/stx211) found a weaker crater peak with revised ages and no significant periodicity when simulations allowed for clustering. [Our reconstruction](research/logs/0003-historical.md) shows how accounting for the range of periods searched can also weaken the evidence. A stable extinction cycle remains an open question.

## Could this timescale have an astrophysical origin?

The [Nemesis hypothesis](https://doi.org/10.1038/308715a0) invoked a [distant solar companion](https://doi.org/10.1038/308713a0) that periodically disturbed the Oort cloud. [Rampino & Stothers (1984)](https://doi.org/10.1038/308709a0) proposed that as the Sun oscillates vertically through the Galactic plane, encounters with interstellar clouds could trigger comet showers. Galactic tides can [change cometary angular momentum](https://doi.org/10.1016/0019-1035%2886%2990060-6) and potentially [modulate the influx of comets](https://doi.org/10.1006/icar.1995.1124). [Randall & Reece (2014)](https://doi.org/10.1103/PhysRevLett.112.161301) explored stronger tides from a thin dark matter disk, motivated by a separate proposed crater period near 35 Myr.

[Feng & Bailer-Jones (2013)](https://doi.org/10.1088/0004-637X/768/2/152) found that a uniform random model explained mass extinction dates as well as their solar orbit models. We ask whether the dynamics alone generate a 26–27 Myr tide strong and coherent enough to affect the Solar System. We integrate the Sun’s orbit in [observationally constrained models of the Milky Way](research/astrophysics.md) and calculate the tide without fitting parameters or phases to extinction or impact dates.

## A candidate 26.46 Myr component in the vertical tide

The Sun crosses the plane twice per vertical oscillation. In our [500 Myr simulations](research/logs/0008-orbits.md), median crossing intervals range from 46 to 54 Myr. A shorter period appears in the **vertical tidal compression** $K(t)=\partial^2\Phi/\partial z^2$, the curvature of the Galactic potential at the Sun. Across a small vertical separation $\Delta z$, the tide produces a relative vertical acceleration of $-K(t)\Delta z$.

In a harmonic potential, vertical curvature is independent of height. In a symmetric, anharmonic disk, it varies with distance from the plane and can contain even harmonics of the vertical frequency $f_z$. Radial motion at frequency $f_R$ can modulate the fourth harmonic. This nonlinear mixing generates sidebands. The lower one has frequency

$$
f_{\mathrm{mix}} = 4f_z - f_R.
$$

Our reference orbit in the [McMillan (2017) potential](https://doi.org/10.1093/mnras/stw2759) has vertical and radial periods of 91.39 and 167.32 Myr. The combination predicts **26.46 Myr**, matching a weak peak in the simulated tide. Because we [selected the combination after inspecting the spectrum](research/logs/0011-sideband.md), the agreement with the historical band is exploratory. The same calculation in other potentials gives different periods and amplitudes.

| Galactic potential | Sideband period | Amplitude relative to mean compression |
| --- | ---: | ---: |
| [McMillan17](https://doi.org/10.1093/mnras/stw2759) | **26.46 Myr** | **0.80%** |
| [Cautun20](https://doi.org/10.1093/mnras/staa1017) | 27.31 Myr | 0.97% |
| [MWPotential2014](https://doi.org/10.1088/0067-0049/216/2/29) | 31.17 Myr | 0.32% |
| [Local smooth model](research/logs/0008-orbits.md) | 26.97 Myr | 0.0205% |

![Vertical tidal spectra for four Galactic potentials comparing reference and nearly circular Solar orbits](results/0011-sideband/sidebands.png)

*Dotted lines mark [periods derived from each reference orbit](results/0011-sideband/diagnostics.csv). Shading marks 26–27 Myr. Reducing radial motion (orange) weakens the sideband but also changes the guiding radius. The 4 Gyr integrations resolve frequencies in static potentials. They cannot establish phase coherence in the evolving Galaxy.*

## Which mass components supply the tide?

In the [six-component calculation](research/logs/0013-components.md), the thin stellar disk supplies **55.7%** of the reference line’s projected amplitude. Atomic and molecular gas together supply **41.8%**. The components reinforce one another. Their combined line power is 2.51 times the sum of their separate powers.

The frequency is less robust. For 512 draws from [McMillan’s joint mass and Solar motion chain](https://doi.org/10.5281/zenodo.6219842) with a separate Solar height distribution, the median period is **25.78 Myr** (5th–95th percentiles 23.95–28.18 Myr). The median amplitude is 0.609% of mean compression. Replacing the exponential stellar disks with smooth profiles weakens the line in every paired draw. The median period shifts to 24.80 Myr when preserving central density or 28.42 Myr when preserving rms height.

We then [refit the vertical mass distribution](research/logs/0014-refit.md) using stellar and gas censuses, Solar motion, the rotation curve and Gaia’s phase spiral. Four profiles overlap the withheld gravity and density estimates. Their median periods range from **26.59 to 27.55 Myr**, but only **24–34%** of the weight in each model lies in 26–27 Myr. The [predicted ranges](results/0014-refit/census_predictions.png) span several million years. The reference value of 26.46 Myr is possible and remains poorly constrained.

With smooth stellar layers, the median share of the sideband amplitude attributed to gas exceeds 97% in both gas models. Changing the vertical gas profile roughly doubles the median amplitude from 0.36% to 0.73% of mean compression. The cold gas distribution and the Galaxy’s radial forces both matter for the strength of the tide.

## Can we predict the phase over 250–500 Myr?

Even if all models begin in phase, uncertainty in their frequencies largely erases a shared timing prediction by 250 Myr. In [paired simulations with a rotating bar and a tilting Galactic plane](research/logs/0015-coherence.md), we also compared each trajectory with its own static counterpart. Across four mass profiles, **18–30%** of the weighted tidal estimates stayed within one eighth of a cycle of that static prediction at 250 Myr. At 500 Myr the range fell to **8–18%**.

The [phase estimates](results/0015-coherence/coherence.png) depend on the measurement window and on how the moving plane is modelled. A [controlled experiment](research/logs/0015-coherence.md#can-a-moving-oscillation-centre-bias-the-crossing-clock) showed that crossing times can shift even when the vertical oscillation keeps its phase. The physical coherence time remains unresolved. [Single-comet calculations](research/logs/0010-comets.md) test a prescribed tide. Whether the mixed component modulates comet arrivals, terrestrial impacts or extinction risk remains open.

## Research documentation

[Research state](STATE.md) · [Mechanisms](MECHANISMS.md) · [Claim ledger](FINDINGS.md) · [Research logs](research/logs/INDEX.md) · [Roadmap](ROADMAP.md) · [Astrophysics review](research/astrophysics.md) · [Bibliography](research/astrophysics.bib)

<details>
<summary>Detailed astrophysical results and research logs</summary>

| Investigation | Main result |
| --- | --- |
| [Astronomical scales](research/logs/0006-landscape.md) | The reference local model gives an 83 Myr vertical oscillation and a 41 Myr interval between plane passages. |
| [Density requirements](research/logs/0007-density.md) | A 26–27 Myr gap requires 0.235–0.260 solar masses per cubic parsec in the harmonic calculation. Thin sheets have less effect at finite Solar amplitude than their central density suggests. |
| [Solar orbit ensembles](research/logs/0008-orbits.md) | Median crossing gaps over 500 Myr are 53.92 Myr in MWPotential2014, 46.14 in McMillan17, 47.93 in Cautun20 and 47.06 in the independent smooth model. Each field uses 128 paired draws and a reference trajectory. |
| [Galactic tide](research/logs/0009-tides.md) | The strongest vertical tidal variations track radial motion. A rotating bar modifies weaker components. |
| [Comet response](research/logs/0010-comets.md) | A first-order torque calculation works well for the selected 10,000 au orbit. Its error reaches 15% for the 50,000 au example. Population flux and impact probability are unmeasured. |
| [Frequency mixing](research/logs/0011-sideband.md) | The exploratory combination 4fz − fR gives 26.46 Myr in the McMillan17 reference with amplitude 0.80% of mean vertical compression. Cautun20 gives 27.31 Myr and MWPotential2014 gives 31.17. |
| [Vertical force profiles](research/logs/0012-profile.md) | Holding midplane and integrated vertical curvature fixed, two local profiles at L = 400 pc differ roughly 48-fold in their own sideband amplitudes. The higher harmonics are sensitive to how the model represents the plane. |
| [Mass components and uncertainty](research/logs/0013-components.md) | A weak sideband persists under profile changes. The dominant source shifts from thin stars to gas when the stellar cusp is smoothed. Only 134 of 512 native model draws give periods of 26–27 Myr. |
| [Galactic mass refits](research/logs/0014-refit.md) | The four primary models allow a broad range of periods. Withholding the spiral constraint reduces the weight in 26–27 Myr to 15–20% in the three stellar fits. |
| [Phase coherence](research/logs/0015-coherence.md) | No perturbed family meets both phase criteria. The bar-only simulations retain much more orbital timing agreement than direct tidal phase agreement. |

</details>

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
python -m pip install -e ".[dynamics]"
python -m experiments.0013-components.run
python -m experiments.0013-components.audit
python -m experiments.0014-refit.fit
python -m experiments.0014-refit.census
python -m experiments.0014-refit.run
python -m experiments.0014-refit.audit
python -m experiments.0014-refit.verify
python -m experiments.0015-coherence.run
python -m experiments.0015-coherence.audit
python -m experiments.0015-coherence.proxies
python -m experiments.0015-coherence.audit --verify
```

The [512 derived McMillan draws](data/processed/galactic/mcmillan-draws.csv) are included under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [0013](research/logs/0013-components.md) for the source download, the short pilot and optional direct galpy validation.

For [0014](research/logs/0014-refit.md), the published [astronomical summaries](data/manifests/vertical-refit.json) and frozen samples are included. The census step accounts for the substellar mass range of the Gaia estimate. The audit applies the resulting weights to the stored trajectories. Run the final verification command alone to check the archived calculation offline.

For [0015](research/logs/0015-coherence.md), start with `python -m experiments.0015-coherence.run --pilot` to check 17 states without replacing the archived outputs. The full calculation uses the frozen 0014 inputs. Run `python -m experiments.0015-coherence.audit --verify` alone to check the stored results.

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
