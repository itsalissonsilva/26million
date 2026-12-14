"""Investigation 0013. Rebuild six potentials per draw and measure coherent tides."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

from itertools import combinations
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import numba

from src.mcmillan import NAMES, Grid, disks, column, local_density
from src.records import Run, read_json, digest
from src.tidal_components import Interpolator, evolve, evaluate, interference, phasors, rates

NAME = "0013-components"


def draw_model(c, d):
    model = dict(c["reference"])
    for key in ("thin", "thick", "HI", "H2"):
        model[key] = [d[key], d.get("rd_"+key, model[key][1]), *model[key][2:]]
    for key in ("bulge", "halo", "rh"):
        model[key] = d[key]
    ic = np.array([d.R, d.z_pc/1000, d.U, d.v0+d.V, d.W])
    return model, ic


def observables(c, g, it, fields, kz, r, model, parts):
    """Study consistency without changing the distribution of draws."""
    def probe(R, z):
        return it.probe(R, z, fields)
    p0, gr, _, _ = probe(r, 0.)
    factor = 2*np.pi*g.G*1e6
    out = dict(rho0=local_density(r, model, parts), vc=np.sqrt(r*gr),
               phi400=probe(r, .4)[0]-p0,
               kz1100=float(CubicSpline(g.rs, kz)(r))/factor)
    for radius in c["radii_kpc"]:
        out[f"vc_{radius}"] = np.sqrt(radius*probe(radius, 0.)[1])
    for height in c["heights_pc"]:
        if height != 1100:
            out[f"kz{height}"] = probe(r, height/1000)[2]/factor
    for key, part in zip(NAMES, parts):
        out["column_"+key] = column(r, part)
    for key, (target, error) in c["observables"].items():
        out["pull_"+key] = (out[key]-target)/error
    out["local_overlap"] = max(abs(out["pull_"+k]) for k in ("rho0", "phi400")) <= 2
    return out


@numba.njit
def reread(path, fields, radial, height):
    work = np.empty((6, 6))
    result = np.empty((len(path), len(fields)))
    for k in range(len(path)):
        evaluate(path[k, 0], path[k, 1], fields, radial, height, work, result[k], True)
    return result


def calculate(c, g, it, fixed, model, ic, profile, case, draw=-1, factor=1.,
              divisor=1, reuse=None, guiding=False):
    phi, kz = g.fields(model, profile, factor)
    fields = it.coefficients(phi)
    parts = list(disks(model, profile, factor))
    if guiding:
        L = ic[0]*ic[3]
        def residual(r):
            return r**3*it.probe(r, 0., fields)[1]-L**2
        rg = brentq(residual, g.rs[0], g.rs[-1])
        ic = np.array([rg, ic[1], 0., L/rg, ic[4]])
    checks = observables(c, g, it, fields, kz, ic[0], model, parts)
    dt = c["step_myr"]/divisor
    length = c["length_myr"]
    stride = round(c["readout_myr"]/dt)
    n = round(length/dt)
    if reuse is None:
        path, y, de, dl = evolve(ic, fields, it.radial, it.height, n, dt, stride)
    else:
        path, de, dl = reuse
        y = reread(path[::stride], fields, it.radial, it.height)
    t = np.arange(n+1)*dt
    fz, fr = rates(t, path)
    f = 4*fz-fr
    u = t[::stride]
    ph, mean = phasors(u, y, [f, 4*fz, 4*fz+fr, fixed])
    half = [phasors(u[m], y[m, :1], f)[0][0, 0] for m in (u<=length/2, u>=length/2)]
    lower = ph[0]
    stats = interference(lower)
    ids = dict(case=case, draw=draw)
    row = dict(**ids, R=ic[0], z_pc=ic[1]*1000, U=ic[2], vphi=ic[3], W=ic[4],
               vertical_myr=1/fz, radial_myr=1/fr, period_myr=1/f, mean_myr2=mean[0],
               amplitude=abs(lower[0]), phase_rad=np.angle(lower[0]),
               carrier=abs(ph[1, 0]), upper=abs(ph[2, 0]), fixed=abs(ph[3, 0]),
               fixed_phase_rad=np.angle(ph[3, 0]), power=stats["power"],
               incoherent=stats["incoherent"], cross_ratio=stats["relative_cross"],
               resultant_ratio=stats["coherence"], phase_shift=np.angle(half[1]*half[0].conjugate())/(2*np.pi),
               radial_span=np.ptp(path[:, 0]), zmax_pc=1000*np.max(abs(path[:, 1])),
               de=de, dl=dl, closure=stats["closure"], power_error=stats["power_error"], **checks)
    components = []
    for j, key in enumerate(NAMES, 1):
        a = lower[j]
        components.append(dict(**ids, component=key, mean_myr2=mean[j], real=a.real, imag=a.imag,
                               modulus=abs(a), phase_rad=np.angle(a),
                               offset_rad=np.angle(a*lower[0].conjugate()), share=stats["shares"][j-1],
                               carrier=abs(ph[1, j]), upper=abs(ph[2, j])))
    pairs = dict(ids)
    for i, j in combinations(range(len(NAMES)), 2):
        pairs[NAMES[i]+"_"+NAMES[j]] = stats["pairs"][i, j]
    return row, components, pairs, (path, de, dl)


def save(folder, name, rows, compress=False):
    d = pd.DataFrame(rows)
    if d.isna().any().any() or not np.isfinite(d.select_dtypes(include="number")).all().all():
        raise ArithmeticError("Missing or invalid values in "+name)
    suffix = ".csv.gz" if compress else ".csv"
    encoding = {"method": "gzip", "mtime": 0, "compresslevel": 6} if compress else None
    d.to_csv(folder/(name+suffix), index=False, lineterminator="\n", float_format="%.12g",
             compression=encoding)
    return d


def references(c, g, it, baseline, ic, folder):
    model = c["reference"]
    phi, _ = g.fields(model)
    fields = it.coefficients(phi)
    with np.load("data/processed/galactic/McMillan17.npz") as d:
        gap = np.max(abs(phi.sum(axis=0)-d["phi"]))
        grad = np.array([it.probe(r, z, fields)[1:3] for r, z in zip(d["rc"], d["zc"])])
        errs = [np.max(abs(grad[:, k]+d[col]))/np.max(abs(d[col])) for k, col in enumerate(["fr", "fz"])]
    metrics = dict(max_grid_difference=gap, withheld_force_errors=errs)
    rows, components, pairs = [], [], []
    fixed = 1/baseline.predicted_myr

    def add(profile, label, grid=g, interp=it, **kwargs):
        row, cc, pp, history = calculate(c, grid, interp, fixed, model, ic, profile, label, **kwargs)
        rows.append(row)
        components.extend(cc)
        pairs.append(pp)
        return history

    native = add("native", "native")
    for p in c["profiles"][1:]:
        add(p, p)
        add(p, "frozen_"+p, reuse=native)
    add("native", "guiding", guiding=True)
    for factor in c["gas_factors"]:
        add("native", f"gas_{factor}", factor=factor)
    for p in c["profiles"]:
        add(p, "step_"+p, divisor=2)
    for check, opts in (("grid", {"refine": 2}), ("basis", {"order": 40, "quad": 2})):
        test_grid = Grid(c, **opts)
        test_it = Interpolator(test_grid)
        for p in c["profiles"]:
            add(p, check+"_"+p, test_grid, test_it)
        del test_grid, test_it

    ref = save(folder, "reference", rows).set_index("case")
    save(folder, "components", components)
    save(folder, "interference", pairs)
    metrics.update(period_error=abs(ref.at["native", "period_myr"]-baseline.predicted_myr),
                   amplitude_error=abs(ref.at["native", "amplitude"]-baseline.fraction))
    for check in ("step", "grid", "basis"):
        for key in ("period_myr", "amplitude"):
            metrics[check+"_"+key] = max(abs(ref.at[check+"_"+p, key]-ref.at[p, key]) for p in c["profiles"])
    tol = c["validation"]
    print("Validation", metrics, flush=True)
    if (gap > tol["grid_kpc2_s2"] or metrics["period_error"] > tol["period_myr"]
            or metrics["amplitude_error"] > tol["amplitude"]):
        raise ValueError("Reference mismatch")
    return metrics, ref


def summarize(c, folder, ensemble, components, samples):
    summary, quantiles = [], []
    native = ensemble[ensemble.case=="native"].sort_values("draw")
    for name, group in ensemble.groupby("case", sort=False):
        d = group.sort_values("draw").copy()
        d["paired_ratio"] = d.amplitude.to_numpy()/native.amplitude.to_numpy()
        d["period_shift"] = d.period_myr.to_numpy()-native.period_myr.to_numpy()
        p = d.period_myr.between(26, 27)
        obs = d.local_overlap
        k = abs(d.pull_kz1100) <= 2
        halves = np.array_split(d.period_myr.to_numpy(), 2)
        result = dict(case=name, n=len(d), in_band=int(p.sum()), occupancy=p.mean(),
                      mc_se=np.sqrt(p.mean()*(1-p.mean())/len(d)),
                      half_median_difference=np.median(halves[1])-np.median(halves[0]),
                      phase_R=abs(np.exp(1j*d.phase_rad).mean()),
                      fixed_phase_R=abs(np.exp(1j*d.fixed_phase_rad).mean()),
                      overlap=int(obs.sum()), kz_ok=int(k.sum()), all_three=int((obs & k).sum()),
                      weaker=int((d.paired_ratio < 1).sum()), net_positive=int((d.cross_ratio>0).sum()))
        summary.append(result)

        def add(key, series):
            q = np.quantile(series, [.05, .50, .95])
            quantiles.append(dict(case=name, quantity=key, n=len(series), q05=q[0], median=q[1], q95=q[2]))

        for key in ["period_myr", "amplitude", "carrier", "upper", "fixed", "mean_myr2", "power",
                    "cross_ratio", "resultant_ratio", "phase_shift", "rho0", "phi400", "vc",
                    "period_shift", "paired_ratio", "zmax_pc", "radial_span",
                    *["kz"+str(h) for h in c["heights_pc"]]]:
            add(key, d[key])
        for key in ["period_myr", "amplitude"]:
            if obs.any():
                add("overlap_"+key, d[key][obs])
        if name=="native":
            add("vc_minus_chain", d.vc.to_numpy()-samples.v0.to_numpy())
            add("kz_minus_chain", d.kz1100.to_numpy()-samples.kz_chain.to_numpy())
        sub = components[components.case==name]
        top = sub.loc[sub.groupby("draw").modulus.idxmax()]
        for part in NAMES:
            rows = sub[sub.component==part]
            result[part+"_largest"] = int((top.component==part).sum())
            for key in ("modulus", "share"):
                add(part+"_"+key, rows[key])
    save(folder, "summary", summary)
    save(folder, "quantiles", quantiles)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pilot", action="store_true", help="Run eight rows in a temporary folder")
    args = parser.parse_args()
    run = Run(NAME)
    if args.pilot:
        from tempfile import TemporaryDirectory
        tmp = TemporaryDirectory()
        run.folder = Path(tmp.name)
    c = run.config
    meta = read_json(c["provenance"])
    if digest(c["samples"]) != meta["sha256"] or c["seed"] != meta["seed"]:
        raise ValueError("Altered sample")
    samples = pd.read_csv(c["samples"])
    if len(samples) != c["draws"] or samples.isna().any().any():
        raise ValueError("Incomplete draws")
    if args.pilot:
        samples = samples.iloc[:8]
    q = read_json(c["reference_orbit"])["reference"]
    ic = np.array([q["R_kpc"], q["z_pc"]/1000, q["U"], q["R_kpc"]*q["omega"], q["W"]])
    baseline = pd.read_csv(c["baseline"]).query(
        "model=='McMillan17' and case=='reference' and radial_order==-1").iloc[0]
    g = Grid(c)
    it = Interpolator(g)
    metrics, ref = references(c, g, it, baseline, ic, run.folder)
    rows, components, pairs = [], [], []
    for draw, d in samples.iterrows():
        model, solar = draw_model(c, d)
        for name in c["profiles"]+["mass_only"]:
            profile, state = ("native", ic) if name=="mass_only" else (name, solar)
            row, cc, pp, _ = calculate(c, g, it, 1/baseline.predicted_myr, model, state, profile, name, draw)
            rows.append(row)
            components.extend(cc)
            pairs.append(pp)
        if (draw+1)%64==0:
            print(draw+1, "of", len(samples), flush=True)
    ensemble = save(run.folder, "ensemble", rows, True)
    indiv = save(run.folder, "draw_components", components, True)
    save(run.folder, "draw_interference", pairs, True)
    summarize(c, run.folder, ensemble, indiv, samples)
    metrics["draws"] = len(samples)
    for key in ("closure", "power_error", "de", "dl"):
        metrics["max_"+key] = max(ref[key].max(), ensemble[key].max())
    print((run.folder/"summary.csv").read_text(), flush=True)
    if max(metrics["max_closure"], metrics["max_power_error"]) >= c["validation"]["relative_closure"]:
        raise ValueError("Coherent sum did not close")
    if args.pilot:
        print(metrics)
        return
    from importlib import import_module
    import_module("experiments.0013-components.figures").plot(run.folder)
    files = [c[k] for k in ("provenance", "samples", "baseline", "reference_orbit")]
    files += ["data/processed/galactic/McMillan17.npz", "data/processed/galactic/McMillan17.json",
              "experiments/0013-components/prepare.py", "experiments/0013-components/figures.py"]
    run.finish(metrics, files, ("numba", "llvmlite"))


if __name__ == "__main__":
    main()
