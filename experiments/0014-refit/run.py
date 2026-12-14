"""Propagate frozen local profile fits through orbits and vertical curvatures."""
import os
for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[key] = "1"

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline
from scipy.stats import spearmanr

from src.mcmillan import Grid
from src.records import Run, digest, read_json
from src.tidal_components import Interpolator, evolve, interference, phasors, rates
from src.vertical_refit import LAYERS, fields

NAMES = (*LAYERS, "bulge", "halo")


def orbit(g, it, p, cfg, base, half=False):
    phi, kz = fields(g, p["fit"], p, cfg, base)
    coeff = it.coefficients(phi)
    R = p["R0"]
    initial = np.array([R, p["z"], p["U"], R*p["omega"], p["W"]])
    dt = base["step_myr"]/(1+half)
    n, stride = round(base["length_myr"]/dt), round(base["readout_myr"]/dt)
    path, tide, energy, angular = evolve(initial, coeff, it.radial, it.height, n, dt, stride)
    t = dt*np.arange(n+1)
    fz, fr = rates(t, path)
    mix = 4*fz-fr
    if mix <= 0:
        raise ValueError("Nonpositive combination frequency")
    ph, mu = phasors(t[::stride], tide, [mix, 4*fz, 4*fz+fr, 1/cfg["reference_period"]])
    cross = interference(ph[0])
    if max(cross["closure"], cross["power_error"]) >= 1.e-8:
        raise ValueError("Component sums inconsistent")
    _, grad, _, _ = it.probe(R, 0., coeff)
    v = np.sqrt(grad*R)
    f = CubicSpline(g.rs, kz)(R)
    lo, hi = cfg["band_myr"]
    row = dict(fz=fz, fR=fr, period=1/mix, mean_K=mu[0], amp_pct=100*abs(ph[0, 0]),
               phase_rad=np.angle(ph[0, 0]), fixed_pct=100*abs(ph[-1, 0]),
               carrier_pct=100*abs(ph[1, 0]), upper_pct=100*abs(ph[2, 0]),
               band=int(lo <= 1/mix <= hi),
               bin_match=int(abs(mix-1/cfg["reference_period"]) <= 1/base["length_myr"]),
               coherence=cross["coherence"], power_ratio=1+cross["relative_cross"],
               closure=cross["closure"], power_error=cross["power_error"],
               max_dE=energy, max_dL=angular, max_z=abs(path[:, 1]).max(),
               rmin=path[:, 0].min(), rmax=path[:, 0].max(),
               vc_error=abs(v-p["vc"]), kz_error=abs(f-p["kz1100"]))
    row.update({name+"_share": val for name, val in zip(NAMES, cross["shares"])})
    row["stellar_share"] = sum(cross["shares"][:2])
    row["gas_share"] = sum(cross["shares"][2:7])
    return row

def validate_samples(path, cfg):
    frozen = read_json(path/"fit_manifest.json")
    for group in ("input_and_code_sha256", "output_sha256"):
        for name, expected in frozen[group].items():
            if digest(name) != expected:
                raise ValueError(f"Fit changed: {name}")
    draws = pd.read_csv(path/"frozen_draws.csv", float_precision="round_trip")
    counts = draws.groupby(["fit", "block"]).size()
    if (set(draws.fit) != set(cfg["fits"]) or len(counts) != len(cfg["fits"])*cfg["blocks"]
            or not (counts == cfg["per_block"]).all() or draws.isna().any().any()):
        raise ValueError("Missing draws")
    return draws, [*frozen["input_and_code_sha256"], *frozen["output_sha256"],
                   path/"fit_manifest.json"]


def summarize(tab, cfg):
    rows, associations = [], []
    for fit, g in tab.groupby("fit", sort=False):
        ref_amp = cfg["reference_amplitude_percent"]
        row = dict(fit=fit, n=len(g), band_n=g.band.sum(), bin_n=g.bin_match.sum(),
                   localized=g.band.mean() >= .9, amplitude_ratio=g.amp_pct.median()/ref_amp,
                   weak=g.amp_pct.median() <= .5*ref_amp,
                   unique_draws=len(g.drop_duplicates(["block", "proposal"])))
        for k in ("period", "amp_pct", "fixed_pct", "mean_K", "fz", "fR", "stellar_share",
                  "gas_share", "cold_share", "coherence", "power_ratio", "carrier_pct", "upper_pct"):
            for label, x in zip(["p05", "p50", "p95"], np.quantile(g[k], [.05, .5, .95])):
                row[k+"_"+label] = x
        rows.append(row)
        for name in ("rho0", "rho100", "rho_dm", "phi400", "kz1100", "column1000", "s_thin",
                     "s_thick", "s_cold", "s_molecular", "stars", "atomic", "molecular",
                     "cold", "W", "stream", "rd", "slope", "vc"):
            associations.append(dict(fit=fit, parameter=name,
                                     rho_period=spearmanr(g[name], g.period).statistic,
                                     rho_amp=spearmanr(g[name], g.amp_pct).statistic))
    summary = pd.DataFrame(rows)
    blocks = tab.groupby(["fit", "block"]).agg(
        period=("period", "median"), amp_pct=("amp_pct", "median"),
        band=("band", "mean"), bin_match=("bin_match", "mean")).reset_index()
    return summary, blocks, pd.DataFrame(associations)


def plot(root, summary, cfg):
    colors = ["#285b89", "#187567", "#ad5828", "#914c73"] + ["#67717c"]*4
    labels = ["Exponential", "Rounded", "Smooth", "Smooth + gas change",
              "Exponential, no spiral", "Rounded, no spiral", "Smooth, no spiral", "Smooth, alternative"]
    order = cfg["fits"]
    data = summary.set_index("fit").loc[order]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.75), sharey=True)
    for ax, k, title, reference in zip(axes, ["period", "amp_pct"],
            ["Combination period (Myr)", "Semiamplitude (% of mean tide)"],
            [cfg["reference_period"], cfg["reference_amplitude_percent"]]):
        ax.axvline(reference, color="#765339", lw=1.1, ls="--")
        if k == "period":
            ax.axvspan(*cfg["band_myr"], color="#e2e8ef")
        for j, c in enumerate(colors):
            lo, mid, hi = data.iloc[j][[k+"_p05", k+"_p50", k+"_p95"]]
            ax.plot([lo, hi], [j, j], color=c, linewidth=2.)
            ax.scatter(mid, j, s=39, facecolor=c, edgecolor="white", zorder=3)
        ax.axhline(3.5, color="#d6dbe2", lw=.8)
        ax.set_title(title, fontsize=11, loc="left", pad=10)
        ax.set_yticks(range(len(order)), labels, fontsize=9)
        ax.set_ylim(len(order)-.45, -.55)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="x", alpha=.15)
    fig.suptitle("Solar tidal predictions after fitting the vertical mass profile",
                 x=.03, y=.96, ha="left", fontsize=14)
    fig.subplots_adjust(left=.21, right=.97, bottom=.19, top=.78, wspace=.10)
    fig.text(.03, .055, "Dots show medians and lines span the 5th–95th percentiles. "
             "Dashes mark the 0013 reference. Shading marks 26–27 Myr.", fontsize=9)
    fig.savefig(root/"predictions.png", dpi=165)
    plt.close(fig)

    checks = pd.read_csv(root/"checks.csv")
    fig, axes = plt.subplots(1, 4, figsize=(11.6, 4.5), sharey=True)
    for ax, key, title in zip(axes, ["phi400", "kz1100", "column1000", "rho0"],
            [r"$\Delta\Phi_{400}$" + "\n(km/s)²", "Force / 2πG at 1.1 kpc\nM☉/pc²",
             "Column at ±1 kpc\nM☉/pc²", "Midplane density\nM☉/pc³"]):
        vals = checks[checks.quantity == key].set_index("fit").loc[order]
        m, e = vals.iloc[0][["target", "sigma"]]
        ax.axvspan(m-2*e, m+2*e, color="#e2e8ef")
        ax.axvline(m, color="#385270", lw=.85)
        for j, c in enumerate(colors):
            r = vals.iloc[j]
            ax.plot([r.p05, r.p95], [j, j], color=c, linewidth=1.8)
            ax.scatter(r.p50, j, s=34, facecolor=c if r.withheld else "white",
                       edgecolor=c, zorder=3)
        ax.set_title(title, fontsize=10)
        ax.set_yticks(range(len(order)), labels, fontsize=9)
        ax.set_ylim(len(order)-.45, -.55)
        ax.tick_params(axis="y", length=0)
        ax.tick_params(axis="x", labelsize=8)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.axhline(3.5, color="#d6dbe2", lw=.8)
    fig.suptitle("Vertical gravity and density checks", x=.03, y=.96, ha="left", fontsize=14)
    fig.subplots_adjust(left=.19, right=.975, bottom=.19, top=.73, wspace=.22)
    fig.text(.03, .055, "Model medians and 5th–95th percentiles. Filled dots indicate withheld quantities. "
             "Shading spans two adopted errors around each measurement.", fontsize=9)
    fig.savefig(root/"gravity.png", dpi=165)
    plt.close(fig)

def main():
    if not hasattr(evolve, "py_func"):
        raise RuntimeError("Install the dynamics extra for the orbit ensemble")
    run = Run("0014-refit")
    cfg, root = run.config, run.folder
    base = read_json(cfg["base"])
    draws, inputs = validate_samples(root, cfg)
    grids = {key: Grid(base, **kw) for key, kw in [
        ("base", {}), ("refine", {"refine": 2}), ("order", {"order": 40, "quad": 2})]}
    engines = {k: (g, Interpolator(g)) for k, g in grids.items()}
    out, tests = [], []
    for (fit, block), group in draws.groupby(["fit", "block"], sort=False):
        for j, p in enumerate(group.to_dict("records")):
            tag = dict(fit=fit, block=block, draw=j, proposal=p["proposal"])
            row = orbit(*engines["base"], p, cfg, base)
            out.append({**tag, **row})
            if j == 0:
                for mode in ["step", "refine", "order"]:
                    pair = engines["base" if mode == "step" else mode]
                    other = orbit(*pair, p, cfg, base, half=mode == "step")
                    delta = {k: other[k]-row[k] for k in
                             ["period", "amp_pct", "mean_K", "gas_share", "band", "bin_match"]}
                    tests.append({**tag, "method": mode, **delta})
        print(fit, block, len(out), flush=True)
    orbits, controls = pd.DataFrame(out), pd.DataFrame(tests)
    joined = pd.concat([orbits, draws.drop(columns=["fit", "block", "proposal"])], axis=1)
    summary, blocks, associations = summarize(joined, cfg)
    for name, df in dict(orbits=orbits, controls=controls, predictions=summary,
                         orbit_blocks=blocks, associations=associations).items():
        if df.isna().to_numpy().any():
            raise ValueError(name)
        df.to_csv(root/(name+".csv"), index=False, lineterminator="\n")
    plot(root, summary, cfg)
    metrics = dict(
        orbits=len(out), controls=len(tests), seed=cfg["seed"],
        max_abs_delta=controls.groupby("method")[["period", "amp_pct", "mean_K", "gas_share",
                                                   "band", "bin_match"]].agg(
                                                       lambda x: x.abs().max()).to_dict(),
        extrema=orbits[["closure", "power_error", "max_dE", "max_dL", "max_z", "rmax",
                        "vc_error", "kz_error"]].max().to_dict(),
        min_radius=orbits.rmin.min(), min_amplitude_pct=orbits.amp_pct.min(),
        counts=summary.set_index("fit")[["band_n", "bin_n"]].to_dict(),
        block_ranges=blocks.groupby("fit")[["period", "amp_pct", "band", "bin_match"]].agg(
            lambda x: float(np.ptp(x))).to_dict())
    run.finish(metrics, inputs, ("numba", "llvmlite"))


if __name__ == "__main__":
    main()
