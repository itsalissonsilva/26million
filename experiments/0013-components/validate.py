"""Optional direct checks against six scalar galpy potentials, independent of our solver."""
import csv
import os
from importlib.metadata import version
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from galpy import potential as gp
from galpy.potential import mwpot_helpers as fn
from galpy.potential import McMillan17 as mc
from scipy.interpolate import RectBivariateSpline

from src.mcmillan import Grid, NAMES
from src.records import read_json


def component(key):
    if key == "bulge":
        return mc.McMillan_bulge
    if key == "halo":
        return mc.McMillan_halo
    i = ["HI", "H2", "thin", "thick"].index(key)
    surf = mc.sigmadict[i]
    shape = mc.hzdict[i]

    def density(R, z):
        if i < 2:
            return fn.expsech2_dens_with_hole(R, z, surf["h"], surf["Rhole"], shape["h"], surf["amp"])
        return fn.expexp_dens(R, z, surf["h"], shape["h"], surf["amp"])

    return gp.DiskSCFPotential(dens=density, Sigma=[surf], hz=[shape], a=2.5, N=30, L=30,
                               ro=mc.ro, vo=mc.vo)


def main():
    if version("galpy") != "1.12.2":
        raise RuntimeError("Use the pinned galaxy extra")
    c = read_json("configs/0013-components.json")
    grid = Grid(c)
    phi, _ = grid.fields(c["reference"])
    rows = []
    for key, data in zip(NAMES, phi):
        print("Direct potential and vertical curvature", key, flush=True)
        pot = component(key)
        spline = RectBivariateSpline(grid.rs, grid.zs, data, kx=5, ky=5)
        for R, z in ((8.2, .05), (8.23, .0208), (9.36, .103)):
            coords = (R/mc.ro, z/mc.ro)
            val = pot(*coords, use_physical=False)*mc.vo**2
            h = pot.z2deriv(*coords, use_physical=False)*(mc.vo/mc.ro)**2
            rows.append(dict(component=key, R=R, z=z, direct_phi=val, direct_zz=h,
                             spline_phi=float(spline.ev(R, z)), spline_zz=float(spline.ev(R, z, dy=2)),
                             rel_phi=float(spline.ev(R, z)/val-1),
                             rel_zz=float(spline.ev(R, z, dy=2)/h-1)))
    out = Path("results/0013-components/galpy-check.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for field in ("rel_phi", "rel_zz"):
        print(field, max(abs(x[field]) for x in rows))


if __name__ == "__main__":
    main()
