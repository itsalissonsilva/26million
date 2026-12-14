"""Paired 0015 integrations. Run from the repository root."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from src.mcmillan import Grid
from src.moving_galaxy import C, SERIES, integrate, parameters, scenario
from src.phase_coherence import circular, contrast, measure, operator, phase, wrap
from src.records import Run, digest, read_json
from src.tidal_components import Interpolator
from src.vertical_refit import fields, quantiles

KEYS = ["fit", "block", "draw", "proposal"]
PHASES = ["paired", "normal", "wide", "own", "fixed", "clock", "clock_fixed", "static_error"]
REFERENCE = "results/0013-components/reference.csv"


def inputs(cfg):
    root = Path(cfg["archive"])
    refit = read_json(cfg["refit"])
    base = read_json(refit["base"])
    paths = [cfg["refit"], refit["base"], REFERENCE, "research/logs/0015-plan.md",
             "experiments/0015-coherence/report.py"]
    # Check every archived sample and orbit against its upstream manifest.
    files = {}
    for prefix in ["fit", "census", "audit"]:
        path = root/(prefix+"_manifest.json")
        doc = read_json(path)
        files.update(doc["input_and_code_sha256"])
        files.update(doc["output_sha256"])
        paths.append(path)
    def read(stem):
        path = root/(stem+".csv")
        if digest(path) != files[path.as_posix()]:
            raise ValueError(path)
        paths.append(path)
        return pd.read_csv(path, float_precision="round_trip")

    sample = read("frozen_draws")
    sample["draw"] = sample.groupby(["fit", "block"]).cumcount()
    for table in [read("orbits")[KEYS+["fz", "fR", "period", "phase_rad", "amp_pct"]],
                  read("census_weights")[KEYS+["ratio"]]]:
        sample = sample.merge(table, on=KEYS, validate="one_to_one", how="outer")
    if sample.isna().any().any() or (sample.ratio <= 0).any():
        raise ValueError("Incomplete draw identities")
    sample = sample[sample.fit.isin(cfg["families"])].sort_values(KEYS)
    counts = sample.groupby(["fit", "block"]).size()
    if len(counts) != len(cfg["families"])*4 or not (counts == 128).all():
        raise ValueError("Unexpected family sizes")
    d = pd.read_csv(REFERENCE).set_index("case").loc["native"]
    reference = dict(fit="reference", block=-1, draw=-1, proposal=-1, R0=d.R,
                     z=d.z_pc/1000, U=d.U, omega=d.vphi/d.R, W=d.W, vc=d.vc,
                     fz=1/d.vertical_myr, fR=1/d.radial_myr, period=d.period_myr,
                     phase_rad=d.phase_rad, amp_pct=d.amplitude*100, ratio=1.)
    return paths, refit, base, reference, sample


def engine(base, refine=1):
    g = Grid(base, refine=refine)
    return g, Interpolator(g)


def potential(engine, p, refit, base):
    g, it = engine
    if p["fit"] == "reference":
        phi = g.fields(base["reference"])[0]
    else:
        phi = fields(g, p["fit"], p, refit, base)[0]
    # Only the summed potential enters the orbit and inertial Hessian.
    return it.coefficients(phi)[0], it.radial, it.height


def simulate(p, par, name, pot, op, cfg, dt):
    ic = np.array([p["R0"], p["z"], p["U"], p["R0"]*p["omega"], p["W"]])
    m = scenario(cfg, par, name, p["R0"], p["vc"])
    data, trail = integrate(ic, *pot, m, dt, cfg["padding_myr"], cfg["max_lag_myr"])
    if not np.isfinite(data).all() or not np.isfinite(trail).all():
        raise ValueError("Nonfinite trajectory")
    result = measure(data, trail, op, cfg, p, dt)
    return data, result


def controls(tag, p, par, cfg, refit, base, fine, pot, op, static, both):
    dt, pad = cfg["step_myr"], cfg["padding_myr"]
    def drift(x):
        return np.max(abs(x-x[pad]))/234**2
    jac, _ = simulate(p, par, "jacobi", pot, op, cfg, dt)
    row = dict(**tag, energy=drift(static[:, 14]),
               angular=np.max(abs(static[:, 15]/static[pad, 15]-1)),
               jacobi=drift(jac[:, 14]+par["speed"]*jac[:, 15]))
    for key, test, step in [("step", pot, dt/2), ("grid", potential(fine, p, refit, base), dt)]:
        _, check = simulate(p, par, "both", test, op, cfg, step)
        diff = phase(check["c"]*both["c"].conj())
        row[key+"_phase"] = np.max(abs(wrap(diff-diff[0])))
        row[key+"_amp_pct"] = np.max(abs(abs(check["c"])-abs(both["c"])))
        row[key+"_clock"] = np.max(abs(check["clock"]-both["clock"]))
    return row


def aggregate(group, fit, name, cfg, block=-1):
    w = np.array([x["ratio"] for x in group])[:, None]
    limit = cfg["tests"]["phase_cycles"]
    lags = np.arange(0, cfg["max_lag_myr"]+1, cfg["spacing_myr"])
    table = dict(fit=fit, scenario=name, block=block, n=len(w), lag=lags)
    def array(k):
        return np.array([x[k] for x in group])
    for k in PHASES+["strength_weighted"]:
        a = array("paired" if k == "strength_weighted" else k)
        wt = w*array("strength") if k == "strength_weighted" else w
        R, direction, frac = circular(a, wt, limit)
        table[k+"_R"], table[k+"_direction"], table[k+"_within"] = R, direction, frac
    if block == -1:
        for k in ["paired", "clock", "fixed", "axis_delta", "method_delta", "amp_pct"]:
            a = array(k)
            if k != "amp_pct":
                a = abs(a)
            vals = []
            for x in a.T:
                valid = np.isfinite(x)
                vals.append(quantiles(x[valid], w[valid, 0]))
            for lab, val in zip(["p05", "p50", "p95"], np.array(vals).T):
                table[k+"_"+lab] = val
        for k in ["weak", "turns_delta", "cross_delta"]:
            table[k+"_fraction"] = np.average(array(k) != 0., axis=0, weights=w[:, 0])
        table["unbracketed"] = np.sum(~np.isfinite(array("clock")), axis=0)
    return pd.DataFrame(table)


def trial(p, par, engines, cfg, refit, base, dumps, checks, endpoints, pack):
    tag = {k: p[k] for k in KEYS}
    dt = cfg["step_myr"]
    ops = {width: operator(p["fz"], p["fR"], width, cfg["nuisance_z_R"])
           for width in [*cfg["windows_myr"], 500]}
    pot = potential(engines[0], p, refit, base)
    for name in cfg["scenarios"]:
        data, s = simulate(p, par, name, pot, ops, cfg, dt)
        if name == "static":
            static, control = data, s
        if name == "both" and p["draw"] <= 0:
            checks.append(controls(tag, p, par, cfg, refit, base, engines[1], pot, ops,
                                   static, s))
        if p["fit"] == "reference":
            trace = pd.DataFrame(data, columns=SERIES)
            trace.insert(0, "t_myr", np.arange(len(trace))-cfg["padding_myr"])
            trace.insert(0, "scenario", name)
            dumps.append(trace)
        vals = contrast(s, control, p, cfg, 1/refit["reference_period"])
        pack[name].append(dict(**vals, ratio=p["ratio"], block=p["block"]))
        for lag in cfg["lags_myr"]:
            j = lag//cfg["spacing_myr"]
            row = dict(**tag, scenario=name, lag=lag, weight=p["ratio"],
                       condition=ops[250][1], amp0_pct=abs(s["c"][0]),
                       **{k: x[j] for k, x in vals.items()})
            for k in ["minR", "maxR", "max_h_pc", "max_z_pc"]:
                row[k] = s[k]
            a, b = s["intervals"]
            for k, z in zip(["first", "last", "whole"], [a, b, s["whole"]]):
                row[k+"_amp_pct"] = abs(z)
                row[k+"_phase"] = phase(z)
            row["half_shift"] = phase(b*a.conjugate())
            endpoints.append(row)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot", action="store_true", help="reference and first row per block, no files")
    pilot = ap.parse_args().pilot
    if not hasattr(integrate, "py_func"):
        raise RuntimeError("Install dynamics extra")
    run = Run("0015-coherence")
    cfg = run.config
    paths, refit, base, ref, df = inputs(cfg)
    rng = np.random.default_rng(cfg["seed"])
    engines = engine(base), engine(base, 2)
    draws, dumps, checks, endpoints, curves, blocks = [], [], [], [], [], []
    for family in ["reference", *cfg["families"]]:
        pack = {k: [] for k in cfg["scenarios"]}
        rows = [ref] if family == "reference" else df[df.fit == family].to_dict("records")
        for j, p in enumerate(rows):
            par = parameters(cfg, None if family == "reference" else rng)
            if pilot and p["draw"] > 0:
                continue
            if p["draw"] <= 0:
                print(family, p["block"], flush=True)
            trial(p, par, engines, cfg, refit, base, dumps, checks, endpoints, pack)
            draws.append({**{k: p[k] for k in KEYS}, **par})
        for name, group in pack.items():
            curves.append(aggregate(group, family, name, cfg))
            if family != "reference":
                for i in range(4):
                    subset = [r for r in group if r["block"] == i]
                    blocks.append(aggregate(subset, family, name, cfg, i))
    results, qc = pd.DataFrame(endpoints), pd.DataFrame(checks)
    curves, blocks = pd.concat(curves), pd.concat(blocks)
    metrics = dict(draws=len(draws), trajectories=len(draws)*len(cfg["scenarios"]),
                   controls=3*len(checks), max_errors=qc.drop(columns=KEYS).max().to_dict(),
                   unbracketed=int(curves.unbracketed.sum()),
                   min_R=results.minR.min(), max_R=results.maxR.max(),
                   max_z_pc=results.max_z_pc.max(), max_relative_pc=results.max_h_pc.max(),
                   max_condition=results.condition.max())
    if pilot:
        print(metrics)
        print(curves.query("fit=='reference' and lag==500")[
            ["scenario", "paired_direction", "clock_direction", "amp_pct_p50"]].round(5))
        return
    if len(draws) != 2049 or len(results) != 2*metrics["trajectories"]:
        raise ValueError("Incomplete run")
    for name, tab in [("draws", pd.DataFrame(draws)), ("reference", pd.concat(dumps)),
                      ("controls", qc), ("endpoints", results), ("curves", curves),
                      ("blocks", blocks)]:
        compressed = name in ["reference", "endpoints", "blocks"]
        file = name+(".csv.gz" if compressed else ".csv")
        compression = dict(method="gzip", mtime=0) if compressed else None
        tab.to_csv(run.folder/file, index=False, float_format="%.11g",
                   lineterminator="\n", compression=compression)
    from .report import report
    metrics.update(report(run.folder, cfg, curves, results, blocks))
    run.finish(metrics, paths, ("numba", "llvmlite"))


if __name__ == "__main__":
    main()
