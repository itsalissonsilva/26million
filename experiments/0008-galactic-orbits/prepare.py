"""Tabulate galpy potentials and reserved direct forces in common physical units."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import sys
import time
from pathlib import Path

import numpy as np
import galpy
from galpy import potential as gp
from galpy.util.conversion import get_physical

from src.records import read_json, write_json, digest

ROOT = Path("data/processed/galactic")
CFG = "configs/0008-galactic-orbits.json"


def generate(name, cfg):
    start = time.perf_counter()
    print("Preparing", name, flush=True)
    pot = getattr(gp.mwpotentials, name)
    units = get_physical(pot)
    ro, vo = cfg["fields"][name]
    np.testing.assert_allclose([units["ro"], units["vo"]], [ro, vo])
    print("Loaded", name, round(time.perf_counter()-start, 2), flush=True)

    def physical(fun, r, z, scaling):
        # Some components support only scalar calls. Preserve ordering either way.
        x, y = r / ro, z / ro
        try:
            out = fun(pot, x, y, use_physical=False)
            if np.shape(out) != x.shape:
                raise TypeError("non-vectorized potential")
        except (TypeError, ValueError, IndexError, AttributeError):
            out = [fun(pot, float(a), float(b), use_physical=False) for a, b in zip(x, y)]
        out = np.asarray(out, float) * scaling
        if not np.isfinite(out).all():
            raise ValueError("Invalid values")
        return out

    r = np.linspace(*cfg["R_grid_kpc"])
    z = np.linspace(*cfg["z_grid_kpc"])
    values = []
    for i, radius in enumerate(r):
        values.append(physical(gp.evaluatePotentials, np.full_like(z, radius), z, vo**2))
        if i % 30 == 0:
            print(name, i, round(time.perf_counter()-start, 2), flush=True)
    rng = np.random.default_rng(cfg["seed"]+1)
    rc = rng.uniform(6.8, 12, cfg["checks"])
    zc = rng.uniform(.0001, .23, cfg["checks"])
    fr = physical(gp.evaluateRforces, rc, zc, vo**2/ro)
    fz = physical(gp.evaluatezforces, rc, zc, vo**2/ro)
    # Store numerical fields, not galpy objects. No pickle needed.
    file = ROOT / (name + ".npz")
    np.savez_compressed(file, R=r, z=z, phi=np.asarray(values), rc=rc, zc=zc, fr=fr, fz=fz)
    meta = dict(model=name, ro_kpc=ro, vo_kms=vo, galpy=galpy.__version__,
                numpy=np.__version__, sha256=digest(file), config_sha256=digest(CFG),
                script_sha256=digest(__file__), elapsed_seconds=round(time.perf_counter()-start, 3))
    write_json(file.with_suffix(".json"), meta)
    print(meta, flush=True)


if __name__ == "__main__":
    ROOT.mkdir(exist_ok=True, parents=True)
    config = read_json(CFG)
    for field in sys.argv[1:] or config["fields"]:
        generate(field, config)
