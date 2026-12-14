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


def full_mass(tab, cfg):
    rows, blocks = [], []
    for fit, g in tab.groupby("fit", sort=False):
        w = g.ratio.to_numpy()
        row = dict(fit=fit, kish=w.sum()**2/(w@w),
                   band=np.average(g.band, weights=w), bin_match=np.average(g.bin_match, weights=w))
        for key in ("period", "amp_pct", "fixed_pct", "mean_K", "gas_share", "stellar_share",
                    "cold_share", "power_ratio", "fz", "fR", "carrier_pct", "upper_pct"):
            for label, value in zip(["p05", "p50", "p95"], quantiles(g[key].to_numpy(), w)):
                row[key+"_"+label] = value
        row["localized"] = row["band"] >= .9
        row["ratio_to_reference"] = row["amp_pct_p50"]/cfg["reference_amplitude_percent"]
        row["weak"] = row["ratio_to_reference"] <= .5
        rows.append(row)
        for j, sub in g.groupby("block"):
            v = sub.ratio.to_numpy()
            blocks.append(dict(fit=fit, block=j, band=np.average(sub.band, weights=v),
                               bin_match=np.average(sub.bin_match, weights=v),
                               period=quantiles(sub.period.to_numpy(), v, [.5])[0],
                               amp_pct=quantiles(sub.amp_pct.to_numpy(), v, [.5])[0]))
    return pd.DataFrame(rows), pd.DataFrame(blocks)


def figure(root, predictions, checks, cfg):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(11.7, 5.1), sharey=True)
    data = predictions.set_index("fit").loc[cfg["fits"]]
    rho = checks[checks.quantity == "rho0"].set_index("fit").loc[cfg["fits"], ["p05", "p50", "p95"]]
    labels = ["Exponential", "Rounded", "Smooth", "Smooth, gas changed",
              "Exponential, no spiral", "Rounded, no spiral", "Smooth, no spiral",
              "Smooth, alternative"]
    for ax, xdata, title in zip(axes, [rho, data.filter(regex="^period_"), data.filter(regex="^amp_pct_")],
                                ["Midplane density\n(solar masses per pc³)", "Period\n(Myr)",
                                 "Semiamplitude\n(% of mean compression)"]):
        if ax == axes[0]:
            m, e = cfg["checks"]["rho0"]
            ax.axvspan(m-2*e, m+2*e, color="#e5edf3")
            ax.axvline(m, color="#607281", lw=1)
        elif ax == axes[1]:
            ax.axvspan(*cfg["band_myr"], color="#e5edf3")
            ax.axvline(cfg["reference_period"], color="#885329", lw=1, ls="--")
        else:
            ax.axvline(cfg["reference_amplitude_percent"], color="#885329", lw=1, ls="--")
        for j, c in enumerate(["#285b89", "#157767", "#a85529", "#854d74"]+["#646e76"]*4):
            a, b, d = xdata.iloc[j].to_numpy()[:3]
            ax.plot([a, d], [j, j], color=c, linewidth=2.)
            ax.scatter(b, j, s=39, color=c, edgecolor="white", zorder=3)
        ax.axhline(3.5, color="#d1d4d8", lw=.9)
        ax.set_yticks(range(len(labels)), labels, fontsize=9)
        ax.set_ylim(len(labels)-.45, -.55)
        ax.set_title(title, fontsize=10, pad=12)
        ax.tick_params(axis="y", length=0)
        ax.tick_params(axis="x", labelsize=9)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.grid(axis="x", alpha=.14)
    fig.suptitle("Galactic mass fits and the lower tidal sideband", x=.027, y=.96,
                 ha="left", fontsize=15)
    fig.subplots_adjust(left=.19, right=.97, bottom=.205, top=.73, wspace=.17)
    fig.text(.027, .072, "Full stellar mass in the 100 pc census. Dots and bars show medians and 5th–95th percentiles. Dashes mark the McMillan17 reference.", fontsize=9)
    fig.text(.027, .030, "Shading shows the Hipparcos density range (two quoted errors) and the historical 26–27 Myr band. Grey rows are sensitivity tests.", fontsize=9)
    fig.savefig(root/"census_predictions.png", dpi=165)
    plt.close(fig)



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
    census_manifest = root/"census_manifest.json"
    inputs.append(census_manifest.as_posix())
    for key, expected in read_json(census_manifest)["output_sha256"].items():
        if digest(key) != expected:
            raise ValueError(key)
    if not read("census_diagnostics").reuse.all():
        raise ValueError("Insufficient corrected orbit sample")
    tab = tab.merge(read("census_weights"), on=["fit", "block", "proposal", "draw"],
                    validate="one_to_one", how="left")
    if tab.ratio.isna().any() or (tab.ratio <= 0).any():
        raise ValueError("Invalid census likelihood ratios")
    predictions, census_blocks = full_mass(tab, cfg)
    figure(root, predictions, read("census_checks"), cfg)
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
        full = g.ratio.to_numpy()
        isolated = (g.bins > 2).to_numpy(dtype=float)
        for model, w in [("primary", np.ones(len(g))), ("tight_slope", stress(g, cfg)),
                         ("isolated", isolated), ("full_mass", full),
                         ("full_tight", full*stress(g, cfg)), ("full_isolated", full*isolated)]:
            row = dict(fit=fit, method=model, n_used=np.count_nonzero(w),
                       kish=w.sum()**2/np.dot(w, w),
                       fraction_in_band=np.average(g.band, weights=w),
                       fraction_in_bin=np.average(g.bin_match, weights=w))
            for k in ("slope", "period", "amp_pct", "vc"):
                for label, x in zip(["p05", "p50", "p95"], quantiles(g[k].to_numpy(), w)):
                    row[k+"_"+label] = x
            results.append(row)
    png = root/"census_predictions.png"
    outputs = {png.as_posix(): digest(png)}
    for name, data in [("census_predictions", predictions), ("census_orbit_blocks", census_blocks),
                       ("resampling", pd.DataFrame(sample)), ("stress", pd.DataFrame(results)),
                       ("resolution", tab[["fit", "block", "draw", "proposal", "bins"]])]:
        dest = root/(name+".csv")
        data.to_csv(dest, index=False, lineterminator="\n")
        outputs[dest.as_posix()] = digest(dest)
    write_json(root/"audit_manifest.json", dict(
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        command="python -m experiments.0014-refit.audit", seed=cfg["seed"],
        dependencies={k: version(k) for k in ("numpy", "pandas", "scipy", "matplotlib")},
        python=platform.python_version(), elapsed_seconds=perf_counter()-start,
        finished_utc=datetime.now(timezone.utc).isoformat(),
        input_and_code_sha256={k: digest(k) for k in inputs}, output_sha256=outputs))
    print(pd.DataFrame(results)[["fit", "method", "n_used", "kish", "slope_p50", "period_p50",
                                 "amp_pct_p50", "fraction_in_band"]].round(4).to_string(index=False))
    print("Largest median shift / 90% width",
          pd.DataFrame(sample).relative_to_90pct_span.abs().max())


if __name__ == "__main__":
    main()
