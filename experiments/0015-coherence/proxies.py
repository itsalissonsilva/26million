"""Exploratory known-phase control for a time-dependent oscillation centre."""
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
import subprocess
from time import perf_counter

import numpy as np
import pandas as pd

from src.orbit import C, roots
from src.phase_coherence import wrap
from src.records import digest, read_json, write_json


def advance(t, x, lags):
    events = roots(t, x)
    if len(events) < 2 or events[0] > 0 or events[-1] < max(lags):
        raise ValueError("Missing brackets")
    angles = np.interp(lags, events, np.arange(len(events))/2)
    return angles-angles[0]


def vertical(t, z, lags):
    return 4*np.array([advance(t, y, lags) for y in (z, np.gradient(z, t))])


def main():
    start = perf_counter()
    root = Path("results/0015-coherence")
    inputs = [root/"reference.csv.gz", root/"reference_phases.csv", root/"audit.json",
              Path("results/0013-components/reference.csv"), Path("configs/0015-coherence.json"),
              Path("research/logs/0015-proxy-plan.md"), Path("experiments/0015-coherence/proxies.py"),
              Path("src/orbit.py"), Path("src/phase_coherence.py"), Path("src/records.py")]
    tab = pd.read_csv(inputs[0])
    primary = pd.read_csv(inputs[1]).set_index(["scenario", "lag"])
    offset = read_json(inputs[2])["diagnostics"]["static_offset_scale_pc"]/1000
    ref = pd.read_csv(inputs[3]).set_index("case").loc["native"]
    cfg = read_json(inputs[4])
    lags = np.array([0, *cfg["lags_myr"]])
    static = tab[tab.scenario == "static"]
    t = static.t_myr.to_numpy()
    A = np.ptp(static.h)/2
    angles = np.arange(32)*2*np.pi/32
    bias = []
    for phi in angles:
        z = A*np.sin(2*np.pi*t/ref.vertical_myr+phi)
        nominal = vertical(t, z, lags)
        for psi in angles:
            shifted = z+offset*np.cos(C*ref.vphi/ref.R*t+psi)
            bias.append(wrap(vertical(t, shifted, lags)-nominal))
    error = np.abs(bias)
    tests = []
    for i, key in enumerate(["crossing", "extrema"]):
        for j in [1, 2]:
            x = error[:, i, j]
            tests.append(dict(method=key, lag=lags[j], median=np.median(x), p95=np.quantile(x, .95),
                              within=np.mean(x <= cfg["tests"]["phase_cycles"])))
    baseline = vertical(t, static.h.to_numpy(), lags)-advance(t, static.Rdot.to_numpy(), lags)
    rows = []
    for name, g in tab.groupby("scenario"):
        np.testing.assert_array_equal(g.t_myr, t)
        timing = vertical(t, g.h.to_numpy(), lags)-advance(t, g.Rdot.to_numpy(), lags)
        delta = wrap(timing-baseline)
        for j in [1, 2]:
            p = primary.loc[(name, lags[j])]
            rows.append(dict(scenario=name, lag=lags[j], direct=p.paired, crossing=p.clock,
                             coarse=delta[0, j], extrema=delta[1, j],
                             cadence_error=abs(wrap(p.clock-delta[0, j]))))
    results = pd.DataFrame(rows)
    results.to_csv(root/"proxy_reference.csv", index=False, lineterminator="\n")
    info = dict(synthetic=tests, amplitude_pc=A*1000, offset_pc=offset*1000, combinations=len(bias),
                max_cadence_error=results.cadence_error.max(),
                command="python -m experiments.0015-coherence.proxies", seed=None,
                sha256={p.as_posix(): digest(p) for p in inputs+[root/"proxy_reference.csv"]},
                commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                elapsed_seconds=perf_counter()-start, finished_utc=datetime.now(timezone.utc).isoformat(),
                dependencies={p: version(p) for p in ("numpy", "pandas", "scipy")})
    write_json(root/"proxies.json", info)
    print(pd.DataFrame(tests).to_string(index=False))
    print(results.round(5).to_string(index=False))
    print(A, offset, info["max_cadence_error"])


if __name__ == "__main__":
    main()
