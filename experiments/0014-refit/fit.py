"""Fit astronomical summaries and freeze draws before evaluating any orbits."""
import os
for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[key] = "1"

from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
import platform
import subprocess
from time import perf_counter

import numpy as np
import pandas as pd

from src.records import digest, read_json, write_json
from src.vertical_refit import Probes, Responses, propose, quantiles, stratify, weights


def summarize(fit, p, w, cfg, n):
    block_w = w.reshape(cfg["blocks"], n)
    ess = w.sum()**2/(w@w)
    blocks = []
    for j, v in enumerate(block_w):
        b = slice(j*n, (j+1)*n)
        row = dict(fit=fit, block=j, ess=v.sum()**2/(v@v), mean_weight=v.mean())
        for key in ("phi400", "rho100", "rho0", "s_thin", "kz1100", "column1000", "slope"):
            row[key] = quantiles(p[key][b], v, [.5])[0]
        blocks.append(row)
    spread = np.ptp([r["phi400"] for r in blocks])
    checks, params = [], []
    for k, x in p.items():
        a, m, b = quantiles(x, w)
        params.append(dict(fit=fit, parameter=k, p05=a, p50=m, p95=b))
        if k in cfg["checks"] or k == "phi400":
            target, err = (cfg["checks"][k] if k in cfg["checks"] else
                           cfg["dynamics"]["phi400"][:2])
            checks.append(dict(fit=fit, quantity=k, p05=a, p50=m, p95=b,
                               target=target, sigma=err, median_offset_sigma=(m-target)/err,
                               fraction_2sigma=w@(abs(x-target) <= 2*err)/w.sum(),
                               tension=b < target-2*err or a > target+2*err,
                               withheld=k in cfg["checks"] or fit.endswith("_free")))
    status = dict(fit=fit, proposals=len(w), positive=int((w > 0).sum()), ess=ess,
                  max_weight=w.max()/w.sum(), phi_median_span=spread,
                  passed=bool(ess >= 1000 and spread <= 5))
    return status, blocks, checks, params


def run(cfg, base, response, power):
    n = 2**power
    counts = cfg["blocks"]
    draws, blocks, checks, params, validation, diagnostics = [], [], [], [], [], []
    proposals = [propose(cfg, base, cfg["seed"]+i, power) for i in range(counts)]
    common = {k: np.concatenate([p[k] for p in proposals]) for k in proposals[0]}
    for family in ["exp", "core", "sech", "sech_gas"]:
        p = response.predict(family, common.copy())
        for fit in cfg["fits"]:
            if fit.removesuffix("_free").removesuffix("_alt") != family:
                continue
            w = weights(fit, p, cfg)
            status, records, diag, intervals = summarize(fit, p, w, cfg, n)
            print(status, flush=True)
            diagnostics.append(status)
            blocks.extend(records)
            checks.extend(diag)
            params.extend(intervals)
            for block in range(counts):
                sub = slice(n*block, n*(block+1))
                idx = stratify(w[sub], cfg["per_block"], cfg["seed"]+100+block)
                tab = pd.DataFrame({k: v[sub][idx] for k, v in p.items()})
                tab.insert(0, "proposal", idx)
                tab.insert(0, "block", block)
                tab.insert(0, "fit", fit)
                draws.append(tab)
                # Direct full expansion at each selected radius, eight checks per block.
                for j in range(8):
                    row = tab.iloc[j]
                    target = np.array([row[k] for k in ("vc", "v6", "v20", "phi400", "kz1100")])
                    values = Probes(base, row.R0).direct(fit, row, cfg, base)
                    values[:3] = np.sqrt(values[:3])
                    error = abs(values-target)
                    validation.append(dict(fit=fit, block=block, draw=j,
                                           speed=error[:3].max(), phi=error[3], force=error[4]))
    tables = dict(frozen_draws=pd.concat(draws, ignore_index=True), summaries=pd.DataFrame(params),
                  blocks=pd.DataFrame(blocks), checks=pd.DataFrame(checks),
                  direct=pd.DataFrame(validation), diagnostics=pd.DataFrame(diagnostics))
    if set(tables["diagnostics"].fit) != set(cfg["fits"]):
        raise ValueError("Incomplete fits")
    return tables


def main():
    start = perf_counter()
    root = Path("results/0014-refit")
    root.mkdir(exist_ok=True, parents=True)
    path = "configs/0014-refit.json"
    cfg = read_json(path)
    base = read_json(cfg["base"])
    response = Responses(cfg, base)
    history = []
    for power in range(cfg["power"], cfg["power"]+3):
        tables = run(cfg, base, response, power)
        history.extend(tables["diagnostics"].to_dict("records"))
        if tables["diagnostics"].passed.all():
            break
    else:
        raise RuntimeError("Unstable weights across scrambles")
    worst = tables["direct"][["speed", "phi", "force"]].max()
    print(worst)
    if (worst > [.2, .5, .2]).any():
        raise ValueError("Refine response splines before propagation")
    outputs = {}
    for name, df in tables.items():
        dest = root/(name+".csv")
        if df.isna().to_numpy().any():
            raise ValueError(name)
        df.to_csv(dest, index=False, lineterminator="\n")
        outputs[dest.as_posix()] = digest(dest)
    files = [path, cfg["sources"], cfg["base"], "research/logs/0014-plan.md",
             "experiments/0014-refit/fit.py", "src/vertical_refit.py", "src/mcmillan.py",
             "src/records.py"]
    write_json(root/"fit_manifest.json", dict(
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        command="python -m experiments.0014-refit.fit", seed=cfg["seed"], history=history,
        dependencies={k: version(k) for k in ("numpy", "pandas", "scipy")},
        python=platform.python_version(), elapsed_seconds=perf_counter()-start,
        finished_utc=datetime.now(timezone.utc).isoformat(),
        input_and_code_sha256={k: digest(k) for k in files}, output_sha256=outputs))


if __name__ == "__main__":
    main()
