"""Correct the substellar accounting on every original proposal. No orbit inputs."""
from .fit import summarize  # also sets BLAS thread counts before numerical imports

from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
import platform
import subprocess
from time import perf_counter

import numpy as np
import pandas as pd

from src.records import digest, read_json, write_json
from src.vertical_refit import Responses, propose, quantiles, weights


def include_substellar(p, cfg):
    # Section 5.3 of Lutsenko et al. integrates the low-mass IMF down to zero.
    stars = cfg["stars"]
    return {**p, "rho100": p["rho100"]/(1-stars["brown_column"]/stars["column"][0])}


def main():
    start = perf_counter()
    root = Path("results/0014-refit")
    manifest = root/"fit_manifest.json"
    original = read_json(manifest)
    for group in ("input_and_code_sha256", "output_sha256"):
        for name, expected in original[group].items():
            if digest(name) != expected:
                raise ValueError(name)
    cfg = read_json("configs/0014-refit.json")
    base = read_json(cfg["base"])
    frozen = pd.read_csv(root/"frozen_draws.csv", float_precision="round_trip")
    n = original["history"][-1]["proposals"]//cfg["blocks"]
    samples = [propose(cfg, base, cfg["seed"]+j, int(np.log2(n))) for j in range(cfg["blocks"])]
    common = {k: np.concatenate([p[k] for p in samples]) for k in samples[0]}
    model = Responses(cfg, base)
    summary, checks, blocks, diagnostics, ratios, errors = [], [], [], [], [], []
    for family in ["exp", "core", "sech", "sech_gas"]:
        before = model.predict(family, common.copy())
        after = include_substellar(before, cfg)
        for fit in cfg["fits"]:
            if fit.removesuffix("_free").removesuffix("_alt") != family:
                continue
            old, new = weights(fit, before, cfg), weights(fit, after, cfg)
            status, records, diag, intervals = summarize(fit, after, new, cfg, n)
            checks.extend(diag)
            blocks.extend(records)
            summary.extend(intervals)
            draws = frozen[frozen.fit == fit].copy()
            idx = (draws.block*n+draws.proposal).to_numpy()
            for key in before:
                np.testing.assert_allclose(draws[key], before[key][idx], rtol=1.e-8, atol=1.e-9)
            factor = new[idx]/old[idx]
            draws["draw"] = draws.groupby("block").cumcount()
            draws["ratio"] = factor
            draws["rho100_full"] = after["rho100"][idx]
            ratios.append(draws[["fit", "block", "draw", "proposal", "ratio", "rho100_full"]])
            status["orbit_kish"] = factor.sum()**2/(factor@factor)
            for row in intervals:
                k = row["parameter"]
                if k in ["rho0", "kz1100", "column1000", "phi400", "rho100", "slope"]:
                    mid = quantiles(after[k][idx], factor, [.5])[0]
                    diff = (mid-row["p50"])/(row["p95"]-row["p05"])
                    errors.append(dict(fit=fit, parameter=k, sample_median=mid,
                                       fit_median=row["p50"], relative_to_90pct_span=diff))
            status["max_shift"] = max(abs(r["relative_to_90pct_span"])
                                      for r in errors if r["fit"] == fit)
            status["reuse"] = bool(status["passed"] and status["orbit_kish"] >= len(draws)/2
                                    and status["max_shift"] <= .10)
            diagnostics.append(status)
            print(fit, status["ess"], status["orbit_kish"], status["max_shift"], status["reuse"])
    outputs = {}
    for name, df in dict(summaries=pd.DataFrame(summary), checks=pd.DataFrame(checks),
                         blocks=pd.DataFrame(blocks), diagnostics=pd.DataFrame(diagnostics),
                         weights=pd.concat(ratios), errors=pd.DataFrame(errors)).items():
        dest = root/("census_"+name+".csv")
        df.to_csv(dest, index=False, lineterminator="\n")
        outputs[dest.as_posix()] = digest(dest)
    inputs = [*original["input_and_code_sha256"], *original["output_sha256"],
              manifest.as_posix(), "experiments/0014-refit/census.py", "research/logs/0014-audit-plan.md"]
    write_json(root/"census_manifest.json", dict(
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        command="python -m experiments.0014-refit.census", seed=cfg["seed"],
        dependencies={k: version(k) for k in ("numpy", "pandas", "scipy")},
        python=platform.python_version(), elapsed_seconds=perf_counter()-start,
        finished_utc=datetime.now(timezone.utc).isoformat(),
        input_and_code_sha256={k: digest(k) for k in inputs}, output_sha256=outputs))
    if not all(r["reuse"] for r in diagnostics):
        raise RuntimeError("New samples required")


if __name__ == "__main__":
    main()
