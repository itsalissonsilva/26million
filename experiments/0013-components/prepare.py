"""Derive the compact CC BY 4.0 McMillan sample from the pinned Zenodo v1 files."""
from pathlib import Path
import hashlib
import subprocess

import numpy as np
import pandas as pd

from src.records import read_json, write_json, digest

ROOT = "https://zenodo.org/records/6219842/files/"
RAW = [
    ("README", "mcmillan-readme.txt", "cebb4c09efc4300898f107d01de1529a",
     "25188759e81819c974ad8f255cb96d30143685e7d77b148f9a1fa06033dca0ee"),
    ("McMillan2017MilkyWayMCMCOutput.csv", "mcmillan-chain.csv", "8613698df17606134739fe669f204d46",
     "a8c2e6899eca0b4be80f13c9394be5912f8c3b447723e136cae63911d34dd780"),
]
KMS = 977.775320024919  # GalPot src/Units.h, kpc/Myr to km/s
G = 4.49865897e-12     # kpc^3/Myr^2 per solar mass
FIXED = {"DiskPar02": .3, "DiskPar03": 0, "DiskPar04": 0, "DiskPar12": .9,
         "DiskPar13": 0, "DiskPar14": 0, "DiskPar20": 53131900., "DiskPar21": 7,
         "DiskPar22": -.085, "DiskPar23": 4, "DiskPar24": 0, "DiskPar30": 2179950000.,
         "DiskPar31": 1.5, "DiskPar32": -.045, "DiskPar33": 12, "DiskPar34": 0,
         "SphrPar01": .5, "SphrPar02": 0, "SphrPar03": 1.8, "SphrPar04": .075,
         "SphrPar05": 2.1, "SphrPar11": 1, "SphrPar12": 1, "SphrPar13": 3, "SphrPar15": 0}


def acquire():
    items = []
    for source, name, md5, sha in RAW:
        url = ROOT+source+"?download=1"
        path = Path("data/raw")/name
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists():
            part = path.with_suffix(".partial")
            subprocess.run(["curl", "-fLsS", "--max-time", "1800", "-C", "-", url, "-o", str(part)],
                           check=True)
            if digest(part) != sha:
                raise ValueError("Changed download")
            part.rename(path)
        if digest(path) != sha or hashlib.md5(path.read_bytes()).hexdigest() != md5:
            raise ValueError(f"Unexpected {name}")
        items.append(dict(source=url, path=path.as_posix(), md5=md5, sha256=sha, bytes=path.stat().st_size))
    return items


def main():
    cfg = read_json("configs/0013-components.json")
    items = acquire()
    raw = pd.read_csv(items[1]["path"])
    if raw.shape != (499999, 51) or raw.isna().any().any() or (raw.N_chain <= 0).any():
        raise ValueError("Incomplete model chain")
    for col, value in FIXED.items():
        if not raw[col].eq(value).all():
            raise ValueError(col)
    d = pd.DataFrame(dict(row0=raw.index, residence=raw.N_chain,
                          thin=raw.DiskPar00/1e6, rd_thin=raw.DiskPar01,
                          thick=raw.DiskPar10/1e6, rd_thick=raw.DiskPar11,
                          bulge=raw.SphrPar00/1e9, halo=raw.SphrPar10/1e9, rh=raw.SphrPar14,
                          HI=raw.DiskPar20/1e6, H2=raw.DiskPar30/1e6,
                          R=raw.R0, U=raw.Usun*KMS, V=raw.Vsun*KMS, W=raw.Wsun*KMS,
                          v0=raw.v0, kz_chain=raw.Kz/(2*np.pi*G*1e6)))
    p = raw.N_chain.to_numpy()/raw.N_chain.sum()
    rng = np.random.default_rng(cfg["seed"])
    which = rng.choice(len(raw), size=cfg["draws"], replace=True, p=p)
    out = d.iloc[which].copy()
    out["z_pc"] = rng.uniform(*cfg["z_pc_range"], len(out))
    out.to_csv(cfg["samples"], index=False, lineterminator="\n", float_format="%.12g")
    summary = {}
    for col in d.columns[2:]:
        x = d[col].to_numpy()
        mean = p @ x
        summary[col] = [mean, np.sqrt(p @ (x-mean)**2), out[col].mean()]
    meta = dict(author="Paul J. McMillan", doi="10.5281/zenodo.6219842", version="v1",
                license="CC BY 4.0 https://creativecommons.org/licenses/by/4.0/",
                retrieved_utc="2026-12-14", raw=items, rows=len(raw), steps=int(raw.N_chain.sum()),
                modifications="Residence-weighted random rows with replacement, converted units, external z_pc",
                units="Msun/pc^2 for disk columns and kz_chain, Msun/pc^3 for central densities, kpc, km/s",
                galpot_units="https://github.com/PaulMcMillan-Astro/GalPot/blob/master/src/Units.h",
                fixed=FIXED, seed=cfg["seed"], n=len(out), unique=len(set(which)),
                file=cfg["samples"], sha256=digest(cfg["samples"]), mean_sd_and_draw_mean=summary)
    write_json(cfg["provenance"], meta)
    print(meta)


if __name__ == "__main__":
    main()
