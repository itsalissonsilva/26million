"""Offline secondary phase diagnostics and integrity checks for 0015."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from src.orbit import C
from src.phase_coherence import circular, wrap
from src.records import Run, digest, read_json, write_json

KEYS = ["fit", "block", "draw", "proposal"]


def reference_figure(root, traces, curves):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axs = plt.subplots(3, 1, figsize=(10, 7.6), sharex=True)
    sub = traces[traces.t_myr.between(0, 500)]
    static, both = (sub[sub.scenario == name] for name in ("static", "both"))
    t = both.t_myr
    grey, blue, orange = "#536376", "#276095", "#ad4f27"
    axs[0].plot(t, both.z*1000, color=blue, label="Solar height in the present frame", lw=1.8)
    axs[0].plot(t, 1000*both.y*np.tan(both.inclination), "--", color=orange,
                label="Moving plane at the Sun’s position", lw=1.6)
    axs[1].plot(t, static.h.to_numpy()*1000, color=grey, label="Static", lw=1.3)
    axs[1].plot(t, both.h*1000, color=orange, label="Bar and tilt", lw=1.7)
    g = curves[(curves.fit == "reference") & (curves.scenario == "both")]
    for k, marker, color, name in [("paired", "o", orange, "Tidal regression"),
                                   ("clock", "s", blue, "Crossings and radial extrema")]:
        axs[2].scatter(g.lag, g[k+"_direction"], marker=marker, color=color, s=24, label=name)
    axs[2].axhspan(-.125, .125, color="#e4ecf3", zorder=-1)
    axs[2].set_ylim(-.54, .54)
    for ax, label in zip(axs, ["Inertial z (pc)", "Disk height (pc)", "Paired shift (cycles)"]):
        ax.set_ylabel(label, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1.), ncol=2, frameon=False, fontsize=9)
        ax.axhline(0., lw=.65, color="#9098a4", zorder=-1)
    axs[2].set_xlim(0, 500)
    axs[2].set_xlabel("Lookback time (Myr)")
    fig.suptitle("The Sun follows the tilting disk in the reference model", x=.04, y=.978,
                 ha="left", fontsize=15)
    fig.subplots_adjust(left=.119, right=.965, top=.865, bottom=.135, hspace=.51)
    fig.text(.04, .035, "One prescribed history. Shading marks ±1/8 cycle. "
             "Phase shifts wrap at ±1/2 cycle. The tidal estimates use centred 250 Myr windows.",
             fontsize=9)
    fig.savefig(root/"reference.png", dpi=160)
    plt.close(fig)


def diagnostics(run, paths):
    root, cfg = run.folder, run.config
    paths.extend(["experiments/0015-coherence/audit.py", "research/logs/0015-audit-plan.md",
                  "configs/0015-coherence.json", "src/phase_coherence.py", "src/orbit.py",
                  "src/vertical_refit.py", "src/records.py"])
    refit = read_json(cfg["refit"])
    paths.append(cfg["refit"])
    paths.append(root/"manifest.json")
    original = read_json(paths[-1])
    for key, expected in original["input_and_code_sha256"].items():
        if digest(key) != expected:
            raise ValueError(key)
    def read(name):
        paths.append(root/name)
        return pd.read_csv(paths[-1])

    tab = read("endpoints.csv.gz")
    traces = read("reference.csv.gz")
    curves = read("curves.csv")
    draws = read("draws.csv")
    old = Path(cfg["archive"])
    paths.extend([old/"orbits.csv", old/"census_weights.csv"])
    prev = pd.read_csv(paths[-2])[KEYS+["phase_rad", "period"]]
    prev = prev.merge(pd.read_csv(paths[-1])[KEYS+["ratio"]], on=KEYS, validate="one_to_one")
    sample = tab[tab.fit != "reference"].merge(prev, on=KEYS, validate="many_to_one")
    n = refit["blocks"]*refit["per_block"]
    if len(sample) != len(cfg["scenarios"])*len(cfg["families"])*n*len(cfg["lags_myr"]):
        raise ValueError("Incomplete draws")
    if tab.duplicated(KEYS+["scenario", "lag"]).any() or len(draws) != 1+n*len(cfg["families"]):
        raise ValueError("Inconsistent identities")
    np.testing.assert_allclose(sample.weight, sample.ratio, rtol=1.e-9)
    static = sample[sample.scenario == "static"].copy()
    for k in ["paired", "normal", "wide", "clock"]:
        np.testing.assert_allclose(static[k].dropna(), 0., atol=1.e-10)
    static["initial_error"] = wrap(static.phase-static.own-static.phase_rad/(2*np.pi))
    sample = sample.merge(static[KEYS+["lag", "initial_error"]], on=KEYS+["lag"],
                          validate="many_to_one")
    limit = cfg["tests"]["phase_cycles"]
    rows = []
    for (family, scenario, lag), g in sample.groupby(["fit", "scenario", "lag"]):
        w = g.ratio.to_numpy()
        w = w/w.sum()
        phi, clock = g.paired.to_numpy(), g.clock.to_numpy()
        agree = abs(wrap(phi-clock)) <= limit
        windows = abs(g.method_delta.to_numpy()) <= limit
        choose = (windows & np.isfinite(clock) & (abs(g.initial_error.to_numpy()) <= limit)
                  & (abs(g.static_error.to_numpy()) <= limit) & ~g.weak.to_numpy(dtype=bool))
        pure = lag*(1/g.period.to_numpy()-1/refit["reference_period"])
        row = dict(fit=family, scenario=scenario, lag=lag, period_only_R=circular(pure, w, limit)[0],
                   phase_agreement=w@agree, window_agreement=w@windows, retained=w@choose,
                   n_retained=choose.sum())
        expected = curves[(curves.fit == family) & (curves.scenario == scenario)
                          & (curves.lag == lag)].iloc[0]
        for k, x in [("paired", phi), ("clock", clock)]:
            R, mu, within = circular(x, w, limit)
            np.testing.assert_allclose([R, within], [expected[k+"_R"], expected[k+"_within"]],
                                       atol=1.e-8)
            if choose.any():
                a, _, b = circular(x[choose], w[choose], limit)
                row[k+"_subset_R"], row[k+"_subset_within"] = a, b
        rows.append(row)
    s, c = np.sin(traces.inclination), np.cos(traces.inclination)
    # Disk unit normal in the inertial frame is (0, -sin i, cos i).
    h = c*traces.z-s*traces.y
    K = -(s*s*traces.Tyy-2*s*c*traces.Tyz+c*c*traces.Tzz)
    np.testing.assert_allclose(h, traces.h, atol=1.e-9)
    np.testing.assert_allclose(K, traces.normal, atol=1.e-11)
    np.testing.assert_allclose(traces.K, -traces.Tzz, atol=1.e-12)
    if "--verify" not in sys.argv:
        reference_figure(root, traces, curves)
    refpath = "results/0013-components/reference.csv"
    paths.append(refpath)
    ref = pd.read_csv(refpath).query("case == 'native'").iloc[0]
    acceleration = 2*cfg["tilt"]["rate"][0]*ref.vphi*C**2
    nu = 2*np.pi/ref.vertical_myr
    summary = dict(rows=len(tab), combinations=len(rows), max_height_error_kpc=abs(h-traces.h).max(),
                   max_normal_error=abs(K-traces.normal).max(), tilt_acceleration_kpc_myr2=acceleration,
                   static_offset_scale_pc=1000*acceleration/nu**2)
    return pd.DataFrame(rows), summary


def main():
    run = Run("0015-coherence")
    paths = []
    data, summary = diagnostics(run, paths)
    root = run.folder
    if "--verify" in sys.argv:
        info = read_json(root/"audit.json")
        for key, expected in info["sha256"].items():
            if digest(key) != expected:
                raise ValueError(key)
        proxy = root/"proxies.json"
        if proxy.exists():
            for key, expected in read_json(proxy)["sha256"].items():
                if digest(key) != expected:
                    raise ValueError(key)
            print("Verified supplementary timing controls")
        pd.testing.assert_frame_equal(pd.read_csv(root/"agreement.csv"), data, check_exact=False)
        print("Verified", len(info["sha256"]), "digests and", summary["rows"], "phase rows")
        return
    data.to_csv(root/"agreement.csv", index=False, lineterminator="\n")
    # The later proxy calculation consumes this manifest, so keep hashes acyclic.
    later = {"audit.json", "proxy_reference.csv", "proxies.json"}
    paths.extend(p for p in root.iterdir() if p.name not in later and p.is_file())
    from datetime import datetime, timezone
    from time import perf_counter
    import subprocess
    write_json(root/"audit.json", dict(
        command="python -m experiments.0015-coherence.audit", diagnostics=summary,
        finished_utc=datetime.now(timezone.utc).isoformat(), elapsed_seconds=perf_counter()-run.start,
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        dependencies=read_json(root/"manifest.json")["dependencies"],
        sha256={Path(p).as_posix(): digest(p) for p in paths}))
    print(summary)


if __name__ == "__main__":
    main()
