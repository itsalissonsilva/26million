"""Secondary diagnostics on the unchanged 0014 samples and orbit outputs."""
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
import platform
import subprocess
from time import perf_counter

import numpy as np
import pandas as pd

from src.records import digest, read_json, write_json
from src.vertical_refit import quantiles


def separation(fz, fr, window):
    """Nearest distinct frequency among the listed terms, in Fourier bins."""
    f = 4*fz-fr
    return window*np.min([np.abs(np.abs(a*fz+b*fr)-f)
                          for a in (0, 2, 4, 6) for b in range(-4, 5)
                          if (a, b) not in [(0, 0), (4, -1)]], axis=0)


def stress(g, cfg):
    dyn = cfg["dynamics"]
    target, stat, sys = dyn["slope"]
    var = stat**2+sys**2
    delta_precision = 1/var-1/(var+dyn["slope_floor"]**2)
    return np.exp(-.5*delta_precision*(g.slope.to_numpy()-target)**2)


def main():
    start = perf_counter()
    path = "configs/0014-refit.json"
    cfg = read_json(path)
    base = read_json(cfg["base"])
    root = Path("results/0014-refit")
    inputs = [path, cfg["base"], "src/records.py", "src/vertical_refit.py",
              "experiments/0014-refit/audit.py", "research/logs/0014-audit-plan.md"]
    def read(name):
        file = root/(name+".csv")
        inputs.append(file.as_posix())
        return pd.read_csv(file)

    draws = read("frozen_draws")
    draws["draw"] = draws.groupby(["fit", "block"]).cumcount()
    tab = draws.merge(read("orbits"), on=["fit", "block", "proposal", "draw"],
                      validate="one_to_one", how="outer", indicator=True)
    if not tab["_merge"].eq("both").all():
        raise ValueError("Draw identity lost")
    tab["bins"] = separation(tab.fz.to_numpy(), tab.fR.to_numpy(), base["length_myr"])
    reference = read("summaries").set_index(["fit", "parameter"])
    results, sample = [], []
    for fit, g in tab.groupby("fit", sort=False):
        for parameter in ("phi400", "rho0", "rho100", "kz1100", "slope", "s_thin",
                          "s_cold", "vc", "stars", "atomic", "column1000"):
            r = reference.loc[(fit, parameter)]
            x = g[parameter].median()
            sample.append(dict(fit=fit, parameter=parameter, exact_median=r.p50,
                               sampled_median=x, median_delta=x-r.p50,
                               relative_to_90pct_span=(x-r.p50)/(r.p95-r.p05)))
        for model, w in [("primary", np.ones(len(g))), ("tight_slope", stress(g, cfg)),
                         ("isolated", (g.bins > 2).to_numpy(dtype=float))]:
            row = dict(fit=fit, method=model, n_used=np.count_nonzero(w),
                       kish=w.sum()**2/np.dot(w, w),
                       fraction_in_band=np.average(g.band, weights=w),
                       fraction_in_bin=np.average(g.bin_match, weights=w))
            for k in ("slope", "period", "amp_pct", "vc"):
                for label, x in zip(["p05", "p50", "p95"], quantiles(g[k].to_numpy(), w)):
                    row[k+"_"+label] = x
            results.append(row)
    outputs = {}
    for name, data in [("resampling", pd.DataFrame(sample)), ("stress", pd.DataFrame(results)),
                       ("resolution", tab[["fit", "block", "draw", "proposal", "bins"]])]:
        dest = root/(name+".csv")
        data.to_csv(dest, index=False, lineterminator="\n")
        outputs[dest.as_posix()] = digest(dest)
    write_json(root/"audit_manifest.json", dict(
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        command="python -m experiments.0014-refit.audit", seed=cfg["seed"],
        dependencies={k: version(k) for k in ("numpy", "pandas", "scipy")},
        python=platform.python_version(), elapsed_seconds=perf_counter()-start,
        finished_utc=datetime.now(timezone.utc).isoformat(),
        input_and_code_sha256={k: digest(k) for k in inputs}, output_sha256=outputs))
    print(pd.DataFrame(results)[["fit", "method", "n_used", "kish", "slope_p50", "period_p50",
                                 "amp_pct_p50", "fraction_in_band"]].round(4).to_string(index=False))
    print("Largest median shift / 90% width",
          pd.DataFrame(sample).relative_to_90pct_span.abs().max())


if __name__ == "__main__":
    main()
