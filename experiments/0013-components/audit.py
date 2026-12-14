"""Independent post-run round-trip checks, including descriptive overlap counts."""
from pathlib import Path

import numpy as np
import pandas as pd

from src.records import digest, write_json

ROOT = Path("results/0013-components")


def audit(folder):
    inputs = ["ensemble.csv.gz", "draw_components.csv.gz", "draw_interference.csv.gz"]
    d, parts, pairs = [pd.read_csv(folder/f) for f in inputs]
    keys = ["case", "draw"]
    e = d.set_index(keys).sort_index()
    if len(e) != 512*6 or e.index.has_duplicates or len(parts) != len(e)*6 or len(pairs) != len(e):
        raise ValueError("Incomplete ensemble")
    a = parts.assign(coef=parts.real+1j*parts.imag).pivot(index=keys, columns="component", values="coef")
    a = a.loc[e.index]
    amp = a.sum(axis=1)
    expected = e.amplitude*np.exp(1j*e.phase_rad)
    np.testing.assert_allclose(amp, expected, rtol=0, atol=1e-11)
    pp = pairs.set_index(keys).loc[e.index]
    if pp.shape[1] != 15 or pp.isna().any().any() or a.isna().any().any():
        raise ValueError("Missing pairs")
    for col in pp:
        i, j = col.split("_")
        term = 2*(a[i]*np.conj(a[j])).to_numpy().real
        np.testing.assert_allclose(term, pp[col], rtol=1e-8, atol=1e-15)
    power = pp.sum(axis=1)+(a.abs()**2).sum(axis=1)
    np.testing.assert_allclose(power, e.amplitude**2, rtol=1e-9, atol=0)
    report = dict(input_sha256={f: digest(folder/f) for f in inputs},
                  max_complex_error=float(abs(amp-expected).max()),
                  max_relative_power_error=float(abs(power/e.amplitude**2-1).max()), cases={})
    for name, rows in d.groupby("case"):
        density = rows.pull_rho0.abs() <= 2
        spiral = rows.pull_phi400.abs() <= 2
        both = density & spiral
        np.testing.assert_array_equal(both, rows.local_overlap)
        band = rows.period_myr.between(26, 27)
        report["cases"][name] = dict(
            n=len(rows), density=int(density.sum()), spiral=int(spiral.sum()), both=int(both.sum()),
            overlap_and_band=int((both & band).sum()),
            all_pairs_positive=int((pp.loc[name] > 0).all(axis=1).sum()))
    return report


if __name__ == "__main__":
    result = audit(ROOT)
    write_json(ROOT/"audit.json", result)
    print(result)
