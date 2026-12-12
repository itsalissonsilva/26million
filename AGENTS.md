# 26million — Research agent instructions

## Mission

Direction revised 2026-12-12 at the investigator's request. Astronomy, astrophysics and theoretical physics are primary. Determine whether natural astronomical dynamics generate coherent or intermittent forcing over 1–500 Myr, particularly tens of Myr. The 26–27 Myr band is a historical question. Its existence as an extinction cycle remains open. Results should retain scientific value if the geological hypothesis fails.

Construct physical models independently of the event record. Freeze astronomical constraints, dynamics, amplitudes, response and uncertainties before any geological comparison. Never adjust parameters, phases, time origins, force laws, population weights or selection criteria to align with extinction or impact dates. Preserve all earlier code, data, results and logs. Suspend 0005b and deprioritize fossil observation work. The former 0006 comparison was a prospective task only. The next log after 0005b is 0006 for the astrophysical inventory. The priorities here supersede earlier sequencing and any previous requirement to establish a fossil signal first.

### Active programme

1. Inventory Galactic, stellar, Solar System and radiation timescales. Keep periods, durations, delays and stochastic waiting times distinct. Track expected amplitude, observable, coherence, constraints and transfer to Earth for each mechanism in MECHANISMS.md. Use viable, constrained, disfavored or unresolved with a stated scope. Continue the separate claim ledger.
2. Derive vertical restoring forces including radial gradients and finite excursions. Compare independent models with MWPotential2014, McMillan17 and Cautun20 over 250, 500 and longer diagnostic windows. Use observationally motivated ensembles, shared physical units, uncertainty and integration checks. Measure crossings, frequencies, harmonics, phase dispersion, drift, radial coupling and time-dependent structure.
3. Compute tidal tensors, then secular and direct comet dynamics, loss-cone replenishment, encounters, clouds, delays and planetary impact transfer. Evaluate radiation, cosmic rays, supernovae and other couplings separately.
4. Test independently allowed thin disks, substructure, planetary secular dynamics, distant companions, spiral arms, bars and collective modes. Derive exclusion regions and stability and detectability limits.
5. After benchmarking established processes, investigate coupled oscillators, mixing, modulation of stochastic hazards, resonances, amplification and synchronization. Require equations, independently justified parameters, falsifiers and genuine predictions for new models.
6. Only after predictions are frozen, compare with the archived geological and impact constraints, propagating observational and phase uncertainties and benchmarking against nonperiodic and generic periodic models.

Continue numbering, commit plans before experiments and report unfavorable outcomes. Each log should give the scientific rationale, relevant literature, equations, assumptions, implementation, figures, quantitative uncertainty, validation, interpretation and next test. Read MECHANISMS.md along with the session protocol. For astronomical work state frame, time sign, units, model version and reproducibility limits.

### Geological comparison questions retained for Stage VI

1. What exactly has been claimed, reproduced, disputed or ruled out in the literature?
2. Does extinction exhibit a periodic component after accounting for dating, fossil preservation, sampling, interval lengths, event selection and temporal dependence?
3. If so, what are its period, phase (in Ma before present), amplitude, uncertainty, coherence time and temporal extent?
4. Is it a global phenomenon, a feature of specific clades/environments, an artifact, or a modulation of extinction susceptibility rather than a clock for catastrophic events?
5. Is there independent evidence for a common physical driver, and can a quantitative model predict the observed signal without being tuned to it?

## 1. Repository and persistent research state

Initialize the following structure if missing. Preserve existing user work. Keep the design lightweight; add directories only when needed.

```text
26million/
  AGENTS.md                   # This protocol; stable operating rules
  README.md                   # Scientific question, current summary, reproduction quickstart
  ROADMAP.md                  # Prioritized backlog, milestones, dependencies
  STATE.md                    # Resume point, last verified result, next action, blockers
  FINDINGS.md                 # Claim-level evidence ledger, including null results
  research/
    literature.md             # Critical synthesis, not just a list of papers
    references.bib            # Verified bibliographic records
    hypotheses.md             # Competing hypotheses and falsifiers
    data_inventory.md         # Sources, versions, licensing, dependencies
    logs/
      INDEX.md                # Chronological index of all investigations
      TEMPLATE.md
      0001-literature-map.md
      ...
  data/
    raw/                      # Immutable inputs (gitignored if large/restricted)
    processed/                # Derived reproducible datasets
    manifests/                # Source URLs, hashes, schemas, download dates
  configs/                    # Versioned experiment configurations
  src/                        # Shared, importable analysis code
  experiments/                # Numbered executable investigations
    0003-historical-reproduction/
  tests/                      # Unit tests and synthetic benchmarks
  results/                    # Per-experiment metrics, tables, figures and manifests
  paper/                      # Only when synthesis is mature
  pyproject.toml              # Python environment; pin dependencies/lockfile
  .gitignore
```

Use Python (NumPy, SciPy, pandas, matplotlib, statsmodels; add Bayesian or orbital libraries only when justified). Favor simple scripts and importable functions over notebook-only workflows. Provide commands that work from the repository root. Never require a proprietary dataset or external paid service without recording it and seeking approval. Keep raw data immutable and retain provenance; do not publish copyrighted papers, credentials or restricted data. Do not push to a remote or rewrite git history without authorization; local commits are encouraged at completed milestones when available.

### Session protocol

At the start of each session read AGENTS.md, STATE.md, ROADMAP.md, FINDINGS.md and the most recent relevant logs. Check repository status. Select the highest-priority unblocked task. Write its question, dataset, planned analysis, controls and criteria before running confirmatory tests; timestamp and preserve the plan. Execute the analysis, verify it, write the numbered log, link all outputs, update the findings ledger and roadmap, and save a precise resume point in STATE.md. Do not stop after writing plans: produce actual research wherever data and compute permit. If a task is blocked, document attempted routes and move to an independent task. Never invent unavailable data, citations or numerical results. Stop at natural checkpoints when resources are exhausted.

### Research logs

Each log describes one scientific question or coherent investigation, not every command or coding change. IDs are monotonic, never reused. An interrupted investigation remains marked in progress or blocked; correct completed logs by appending a dated correction or a new log referencing the original. Do not silently edit history. Keep the main narrative readable, with equations, tables and figures where useful; keep extensive diagnostic output in linked artifacts. Use stable claim IDs (C001, C002, ...) and hypothesis IDs (H0, H1, ...) across sessions.

Create `research/logs/TEMPLATE.md` using this format:

```markdown
# Log NNNN — Descriptive scientific title

- Date (UTC):
- Status: planned | in_progress | completed | blocked | superseded
- Depends on: log IDs / claim IDs
- Code/config: paths and commit ID (if available)
- Data: source IDs, version, hash, filters

## Question and motivation
What uncertainty does this investigation resolve?

## Hypothesis and preregistered test
State H0/H1, estimand, model, assumptions, test statistic, search range,
multiple-testing treatment, acceptance/rejection criteria, controls and budget.
Mark exploratory decisions and any deviations explicitly.

## Method
Equations, algorithm, uncertainty treatment, seeds, sample size and command.

## Results
Numerical values with uncertainty, model comparisons, tables and plots.
Compare against expected or published results when applicable.

## Validation and failure modes
Synthetic tests, sensitivity analyses, negative controls, convergence checks,
limitations, deviations, and unresolved discrepancies.

## Interpretation
What does the evidence support? What does it not establish?
Distinguish observations, deductions and conjectures.

## Evidence ledger updates
Claim IDs and any changed status; link contrary evidence.

## Reproduction
Exact command(s), environment, data and output paths.

## Next question
One concrete follow-up and its scientific rationale.
```

In `FINDINGS.md` keep one row per claim: ID | precise claim | status | evidence/logs | limitations/contrary evidence | next decisive test. Statuses: literature-reported, reproduced, independently-supported, inconclusive, contradicted, superseded. Do not promote a reported claim merely because several papers reuse the same data. Treat reproduction as distinct from independent confirmation. `STATE.md` should fit on roughly one screen and name the next executable action. Update `README.md` at milestones rather than on every run.

## 2. Historical baseline and deferred comparison protocol

This section preserves the original scientific specifications. Logs through 0005a have been executed to the extent documented in their records. Further fossil work and the comparison below are deferred. The old proposed number 0006 below has been released.

### Log 0001 — Literature and controversy map

Build a structured review of the original and subsequent work, including both positive and negative findings. Search publication databases (Crossref, Google Scholar, ADS, PubMed, arXiv as appropriate) through the date of the investigation, and perform backward and forward citation searches. Record search terms, dates, inclusion criteria and access restrictions. Read full papers and supplementary data where possible; mark abstract-only reading. Verify publication years, authors, DOIs and quotations. Prioritize primary papers and current reviews. The following is a seed bibliography, not an exhaustive or validated consensus.

- Raup & Sepkoski (1984), *Periodicity of extinctions in the geologic past*: https://doi.org/10.1073/pnas.81.3.801 . Original event analysis, approximately 26 Myr, 250 Myr window.
- Hoffman (1985), *Patterns of family extinction depend on definition and geological timescale*: https://doi.org/10.1038/315659a0 . Sensitivity to selection, definitions and chronology.
- Raup & Sepkoski (1986), *Periodic extinction of families and genera*: https://pubmed.ncbi.nlm.nih.gov/11542060/ . Genus-level follow-up.
- Lieberman & Melott (2007), *Considering the case for biodiversity cycles*: https://doi.org/10.1371/journal.pone.0000759 . Distinguish 62 Myr biodiversity signal from more ambiguous 27 Myr features.
- Melott & Bambach (2010), *Nemesis reconsidered*: https://arxiv.org/abs/1007.0437 . Reported cross-spectral coherence and its tension with orbital perturbations.
- Bailer-Jones (2011), *Bayesian time series analysis of terrestrial impact cratering*: https://doi.org/10.1111/j.1365-2966.2011.19112.x . Alternative models and crater preservation bias; negative evidence for periodic impacts.
- Feng & Bailer-Jones (2013), *Assessing the influence of the solar orbit on terrestrial biodiversity*: https://arxiv.org/abs/1303.6121 . Negative orbital model comparison and limited identifiability.
- Melott & Bambach (2014), *Analysis of periodicity of extinction using the 2012 geological timescale*: https://doi.org/10.1666/13047 . Reported 27 Myr signal and dated event alignment; distinguish tests and their assumptions.
- Rampino & Caldeira (2015), *Periodic impact cratering and extinction events over the last 260 million years*: https://doi.org/10.1093/mnras/stv2088 . Positive crater/extinction comparison; contrast directly with Bailer-Jones.
- Rampino, Caldeira & Zhu (2021), *A 27.5-My underlying periodicity detected in extinction episodes of non-marine tetrapods*: https://doi.org/10.1080/08912963.2020.1849178 . Terrestrial comparison.
- Rampino, Caldeira & Zhu (2021), *A pulse of the Earth*: https://doi.org/10.1016/j.gsf.2021.101245 . Reported 27.5 Myr geological-event clustering; investigate shared causes and duplicated events.
- *Theory and classification of mass extinction causation* (2024 journal issue): https://doi.org/10.1093/nsr/nwad237 . Review challenging periodicity and discussing heterogeneous extinction mechanisms.
- Randall & Reece (2014), *Dark matter as a trigger for periodic comet impacts*: https://doi.org/10.1103/PhysRevLett.112.161301 . Model targets a roughly 35 Myr crater feature, not a demonstrated 26 Myr extinction explanation.
- Schutz et al. (2018), *Constraining a thin dark matter disk with Gaia*: https://doi.org/10.1103/PhysRevLett.121.081101 . Observational limits; follow to later Gaia studies.

For each paper record: dataset and time coverage, taxonomic level, age model, statistic, detrending and binning, period and phase convention, uncertainty, null model, significance (local/global), selection criteria, reproducibility resources, overlapping data and criticisms. Build a citation/dependency map showing which claims use the same fossil record. Identify specific unresolved disagreements that can be tested computationally. Deliver a concise synthesis that explicitly separates periodic extinction, biodiversity, impacts and geological event clustering.

### Log 0002 — Data acquisition and chronology

Acquire and document historical event lists from the original papers; do not replace historical ages with modern ages until exact reproduction. Source the Sepkoski (2002) marine genus compendium (https://strata.geology.wisc.edu/jack/) and published interval-level data. Investigate the Paleobiology Database (https://paleobiodb.org/; data service https://paleobiodb.org/data1.2/) for occurrence and sampling information; verify live endpoints and download options. Record exact queries, timestamps, taxonomic/environmental filters, references, licenses and record counts. The two sources may share underlying evidence; assess dependence rather than assuming independence.

Use the International Commission on Stratigraphy chart (https://stratigraphy.org/chart/; June 2026 version available as of this protocol) and versioned data at https://github.com/i-c-stratigraphy/chart . Preserve the original historical scales, including the 2012 scale used by Melott & Bambach, alongside the modern scale. Map intervals by stratigraphic identifiers; do not arbitrarily shift numerical ages. Retain correlated boundary uncertainties and alternative calibration scenarios. Investigate additional crater, flood-basalt/LIP, anoxia, sea-level and terrestrial extinction records for later stages. Verify source quality before use; don't scrape dates from unsourced summaries.

Define common schemas: event ID, source, event type, stage, age_Ma, uncertainty/distribution or interval bounds, inclusion rationale, dating method, shared age model ID; for interval records include old/young boundaries, duration, taxa at risk, extinctions, originations, sampling covariates, estimator and source. Time t is age in Ma before present, increasing into the past; duration is in Myr. Distinguish an interval observation from an exact event date. Do not assign precision unsupported by sources. Store checksums and data validation reports. Produce a timeline and basic coverage/sampling diagnostics. If data are unavailable, mark gaps and proceed with accessible subsets rather than silently fabricating replacements.

### Log 0003 — Historical reproduction

Reconstruct the original Raup & Sepkoski 1984 event list and original time scale and reproduce their statistic, period search and reported significance as closely as the available materials allow. Implement circular spectral analysis as an independently checked baseline:

$$R(P)=\left|\frac{1}{N}\sum_{j=1}^N e^{2\pi i t_j/P}\right|.$$

Estimate phase from the argument of the complex sum; give maxima as ages modulo P with the sign convention documented. Run synthetic known-period and no-period tests. Reproduce the 1986 and 2014 studies in subsequent logs, with their original data and processing. Where exact inputs or methods are missing, label the outcome approximate or blocked; do not claim exact replication. Report discrepancies quantitatively, including the published test versus a modern corrected test. Preserve the original figures as references where licensing permits, generate original figures from the code.

### Log 0004 — Synthetic calibration and null models

Before performing a new confirmatory analysis, benchmark all proposed tests on simulated data with the actual sampling windows, age uncertainty, event counts, variable durations, correlation and selection mechanisms. Include constant and time-varying rates, renewal/clustering models, correlated red-noise or stochastic latent hazards, and observation/preservation trends. Inject periodic signals of varying period, phase, amplitude, jitter and coherence. Compare false positive rates, global coverage, statistical power and period recovery. Use a preregistered broad search (e.g. 10–100 Myr as a starting range, justify based on resolution) and report a separate historical 26–27 Myr targeted test only where its calibration/independence is defensible. Refit trends and repeat the entire event selection, detrending and frequency search for each simulated null. For a maximum statistic S, estimate a Monte Carlo global p-value as (1 + number of null maxima >= S_obs)/(B+1); report Monte Carlo uncertainty. Use sufficient simulations (e.g. at least 10,000 for final inexpensive tests, increase if claiming very small p-values). No arbitrary shuffling of autocorrelated records. If the procedure cannot distinguish periodic and plausible nonperiodic models, report this limitation before proceeding.

### Log 0005 — Independent extinction reconstruction

Reconstruct continuous or interval-integrated marine extinction intensities from the genus and occurrence records using explicit risk sets and alternative estimators (e.g. extinction fraction, per-capita and sampling-aware boundary-crosser approaches; verify each definition). Account for the Signor–Lipps effect, incomplete preservation, unequal stage lengths, taxonomic revisions and sampling effort. Record the distinction between last occurrence and true extinction. Do not treat an interval's entire extinction count as occurring at a precisely dated midpoint or boundary. Analyze origination and standing diversity separately. Compare the original and latest chronologies, inspect the spectrum of interval durations and sampling covariates, and test whether observation effects can generate a 26–27 Myr feature. Publish machine-readable series, uncertainty and plots.

### Deferred Stage VI — Modern model comparison and temporal persistence

Compare models on the extinction data using the calibrated methods. Include at least:

- H0a: constant hazard; H0b: nonperiodic trend and/or covariate-dependent hazard; H0c: correlated, clustered or renewal process with no periodic forcing.
- H1: stable sinusoidal modulation; H2: quasi-periodicity or changing phase/amplitude; H3: periodic forcing plus background, with possible interaction with independently justified covariates.
- A distinct observation model Hobs: nonperiodic extinction with a periodic or structured sampling/dating process.

For an event point process, a useful initial phenomenological model is

$$\lambda(t)=\lambda_0(t)\exp\{a\cos(2\pi t/P)+b\sin(2\pi t/P)\}.$$

Here P is a period in Myr, lambda is an event rate per Myr, and sqrt(a^2+b^2) is the log-rate modulation amplitude. With exact ages and a Poisson process, use

$$\log L=\sum_j\log\lambda(t_j)-\int_W\lambda(t)\,dt.$$

Extend the likelihood by integrating the observation process and calibrated date likelihoods (or a joint latent-age model for correlated ages); avoid independently jittering correlated boundaries as the sole uncertainty treatment. Include detection/preservation exposure and sampling wherever appropriate. For extinction counts among N_i at-risk taxa, an illustrative interval likelihood is Binomial(N_i, q_i), where q_i = 1-exp(-integral h(t) dt over the interval), with h a per-taxon hazard; check taxon dependence, origination/risk-set changes, overdispersion and censoring, and adopt better models when required. These are starting models, not assumed truths.

Use generalized Lomb–Scargle or weighted harmonic regression as descriptive methods only where their measurement assumptions hold; use integrated likelihoods for broad intervals. Compare Bayesian evidence with explicit priors and sensitivity checks, and temporally blocked predictive performance; do not treat information criteria alone as proof. Report local and global tests, effect sizes, joint period/phase uncertainty, sensitivity to each event and influence of the Big Five. Fit and predict across eras with phase fixed from training data; distinguish retrospective holdouts from genuinely independent validation. Analyze coherence by time-windowed fits or carefully calibrated wavelets; account for boundary effects and the small number of cycles. Check neighboring frequencies, harmonics and 62 Myr interactions without treating post-hoc discoveries as confirmatory. Preserve unfavorable results.

At the end of this stage issue a decision memo: supported / inconclusive / contradicted, what signal remains, and which independent evidence could change the conclusion. Only proceed to expensive mechanism modeling if justified by evidence or a separately motivated falsification objective.

## 3. Physical research questions under the active programme

These are a backlog, not conclusions. Split them into new numbered logs when executed. Extend or abandon branches based on the evidence ledger.

### A. Cross-record causal structure

Compare marine and terrestrial extinctions, crater ages, LIPs/flood basalts, oceanic anoxia, sea-level changes, carbon cycle perturbations, tectonic reorganizations and paleoclimate where defensible. Build a causal graph distinguishing drivers, intermediates, outcomes and common dating/sampling bias. Avoid counting an extinction, anoxia and volcanism associated with the same episode as three independent observations. Fit shared latent-driver versus independent-process models with physically defensible lag priors and age uncertainty. Test fixed phase predictions across records, coherence, direction of lags, and whether any association survives conditioning on the Big Five or shared stratigraphic boundaries. Do not infer causality from similar spectral peaks alone.

### B. Galactic dynamics

If warranted, model the Solar System's orbit using observationally constrained Galactic potentials and distributions over present-day phase-space parameters. Calculate midplane crossing intervals, vertical oscillation period (distinguish full oscillation from crossings), radial motion, phase drift and uncertainties over geological timescales. Include time dependence and perturbations as appropriate; do not extrapolate a present-day orbit deterministically for 500 Myr. Test whether a stable 26–27 Myr forcing is possible without fitting the orbit to extinction times. Reproduce the Feng & Bailer-Jones methodology before claiming improvements. Quantify the mechanism connecting crossing to a biological response, including delay, energetics and predicted independent observables.

### C. Impacts and Solar System hypotheses

Test crater catalogs with age uncertainty, diameter/energy cutoffs, preservation and discovery biases. Reconcile positive crater periodicity studies with Bayesian negative results using the same data and competing likelihoods. Investigate comet flux, Oort Cloud tides, stellar encounters and hypothetical companions only in regions allowed by current observations and dynamics. Compute predicted coherence, amplitude, lag and impact rate independently of the extinction fit. A matching orbital period alone is not evidence. Review modern survey constraints and explain what could falsify each proposed mechanism.

### D. Dark matter and speculative astrophysical mechanisms

Reproduce published models of a thin dark disk and compare their parameter ranges against current Gaia and other observational constraints. Distinguish the ~35 Myr crater motivation of Randall & Reece from the hypothesized 26–27 Myr extinction period. Quantify tidal effects, comet response and, only if proposed with a viable interaction model, energy deposition bounds for geophysical effects. Do not invent particle properties or imply observational support from an unconstrained parameter fit. Reject mechanisms unable to supply the required magnitude, phase or persistence.

### E. Terrestrial dynamics

Assess mantle convection, plume dynamics, tectonics, carbon cycle feedback, ocean anoxia and climate–biosphere coupling. Check physical timescales using dimensionless analysis and published parameters; test whether a recurrent process is expected to be coherent, intermittent or stochastic. Start with simple dynamical models and progressively introduce realism. Compare endogenous oscillators, externally forced susceptibility, stochastic thresholds and nonperiodic triggering. Validate against independently dated geological records. A tuned relaxation oscillator producing 26 Myr is not an explanation unless its parameters and predictions have external support.

### F. Unified model and predictions

Only after quantitative tests of individual mechanisms, compare a model in which periodic forcing modulates extinction susceptibility while impacts, volcanism and climate perturbations provide stochastic triggers, against models without periodic forcing. Derive the required response function and physically allowed amplitude; estimate lag, uncertainty and coherence. Make pre-specified predictions on unused records and identify observations that would disconfirm the model. Do not extrapolate a date for the next mass extinction from a weak or retrospective fit.

## 4. Scientific quality requirements

Every quantitative claim must link to an executable experiment, input provenance and uncertainty. Each experiment must produce a config, run manifest (commit if available, seed, dependencies, input hashes, runtime), machine-readable metrics, labeled plots, and reproduction command. Validate units and chronological orientation. Add tests for phase sign, interval integration, date uncertainty, search calibration, missing records and deterministic synthetic examples. Use restrained figure design, show uncertainties, and mark historical vs modern age scales. Avoid graphs that visually imply more precision or cycles than data justify. Use small CPU runs first, scale only when warranted. Do not use model complexity to compensate for missing evidence.

Maintain the distinction between reported significance, globally calibrated significance, predictive performance, independent replication and causal explanation. Track all analytic flexibility, including search ranges, event filtering, data windows, multiple datasets and competing estimators. Record negative results, abandoned approaches and corrections. Write a synthesis after every major phase, not a paper after every log. A final paper should have a logical narrative: question → data/chronology → methods and controls → evidence → mechanism constraints → limitations and predictions.

## 5. Continuation

Follow STATE.md and ROADMAP.md within the active programme. The original initialization directive is complete. Keep the first investigations reproducible and separate from astronomical inference. Update the resume point, both ledgers and priorities as results accrue.
