"""Offline verification of the multi-stage 0014 calculation."""
from pathlib import Path

import numpy as np
import pandas as pd

from src.records import digest, read_json


def main():
    root = Path("results/0014-refit")
    cfg = read_json("configs/0014-refit.json")
    comparisons = 0
    for prefix in ("fit_", "census_", "", "audit_"):
        manifest = read_json(root/(prefix+"manifest.json"))
        for group in ("input_and_code_sha256", "output_sha256"):
            for k, expected in manifest.get(group, {}).items():
                if digest(k) != expected:
                    raise ValueError(k)
                comparisons += 1
    draws = pd.read_csv(root/"frozen_draws.csv")
    draws["draw"] = draws.groupby(["fit", "block"]).cumcount()
    keys = ["fit", "block", "proposal", "draw"]
    joined = draws.set_index(keys)
    for name in ["orbits", "census_weights", "resolution"]:
        other = pd.read_csv(root/(name+".csv")).set_index(keys)
        joined = joined.join(other, how="outer", validate="one_to_one")
    if (len(joined) != len(cfg["fits"])*cfg["blocks"]*cfg["per_block"] or
            not np.isfinite(joined.to_numpy()).all()):
        raise ValueError("Incomplete trajectories")
    np.testing.assert_allclose(joined.period*(4*joined.fz-joined.fR), 1., atol=1.e-10)
    np.testing.assert_allclose(joined.gas_share+joined.stellar_share+
                               joined.halo_share+joined.bulge_share, 1., atol=1.e-8)
    diag = pd.read_csv(root/"census_predictions.csv").set_index("fit")
    for name, sub in joined.groupby("fit"):
        periods = sub.period.to_numpy()
        band = (periods >= cfg["band_myr"][0]) & (periods <= cfg["band_myr"][1])
        np.testing.assert_allclose(np.average(band, weights=sub.ratio), diag.loc[name, "band"])
    print(f"{comparisons} SHA-256 comparisons and {len(joined)} trajectory identities verified")


if __name__ == "__main__":
    main()
