# Research state · 2026-12-12 UTC

**C010 remains inconclusive.** The historical fits and alignment count reproduce. Search and chronology sensitivity, low power and observation gaps prevent a stable-hazard inference. No causal model selected.

**Last verified milestone** · [0005a](research/logs/0005a-observation.md), run code 2cdffc9, results 9660b48. Genus labels appeared in 9,035/19,009 bracketed stage pairs. Resolving a 0.01 Myr chart discrepancy admitted 610 PBDB records. Seven experiment manifests checked, 11 tests passed. [Evidence](FINDINGS.md) · [Priorities](ROADMAP.md) · [Log index](research/logs/INDEX.md)

**Resume** · Read [AGENTS.md](AGENTS.md), the ledger, roadmap, [0004](research/logs/0004-calibration.md), [0005](research/logs/0005-ranges.md) and 0005a. From the root in the [environment](README.md) run

```sh
git status --short --branch
python experiments/0002-inputs/verify.py
python -m pytest -q -p no:cacheprovider
```

**Next investigation 0005b** · Can duration and collection effort predict withheld-stage occurrence among bracketing bivalve genera? Write a dated plan before fitting. Use the [frozen occurrences](data/processed/pbdb-bivalvia-2026-12-12.csv.gz) and [stage audit](results/0005a-observation/audit.csv). Compare a constant baseline with effort and duration under contiguous held-out blocks, both Aquitanian calibrations and both bracketing rules. Keep empty stages distinct. This diagnoses observation bias before any hazard search.

**Outstanding** · Need the 1984 intensity ranks and boundaries, original 1986 series and 2014 substage reductions. Continue retrieval separately. Block 0006 until observation, shared dating, power and search calibration are adequate. No mechanism fitting or future extinction forecast.
