"""A deliberately descriptive first pass at stage-integrated marine range endings."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata

from src.ranges import match_stages, summarize
from src.records import Run, digest, read_json


def sepkoski(cfg, stages):
    raw = rdata.read_rda(cfg["raw"])["sepkoski_raw"]
    genera = rdata.read_rda(cfg["harmonized"])["sepkoski"]
    if not raw.iloc[:, :4].equals(genera.iloc[:, :4]):
        raise ValueError("Raw and translated taxa are no longer in the same order")
    key = pd.read_csv(cfg["crosswalk"]).set_index("code", verify_integrity=True)
    single = key[key.interval_max == key.interval_min].interval_max
    index = dict(zip(stages.stage, stages.index))
    index["Late Pleistocene"] = index["UpperPleistocene"]
    genera["first"] = genera.interval_max.map(index)
    genera["last"] = genera.interval_min.map(index)
    # Require a literal unique code-to-stage match. Retain Recent survivors in the risk set.
    first_ok = raw.FOS.map(single).eq(genera.interval_max)
    last_ok = raw.LOS.map(single).eq(genera.interval_min) | raw.LOP.eq("R")
    genera["strict"] = (first_ok & last_ok).fillna(False)
    dup = genera.duplicated(["phylum", "class", "order", "genus"], keep=False)
    valid_name = ~genera.genus.isin(["uncertain", "incertae sedis"])
    valid_age = genera["first"] <= genera["last"]
    kept = genera[~dup & valid_name & valid_age].copy()
    stats = dict(source_rows=len(raw), duplicate_key_rows=int(dup.sum()),
                 unresolved_names=int((~valid_name).sum()), invalid_or_unmapped=int((~valid_age).sum()),
                 included=len(kept), strict_rows=int(kept.strict.sum()))
    return kept, stats


def main():
    run = Run("0005-ranges")
    cfg = run.config
    manifest = "data/manifests/downloads.json"
    report = "results/0002-inputs/metrics.json"
    hashes = read_json(manifest)
    for key in ["raw", "harmonized", "crosswalk"]:
        if digest(cfg[key]) != hashes[Path(cfg[key]).name]["sha256"]:
            raise ValueError(f"Snapshot changed for {key}")
    if digest(cfg["occurrences"]) != read_json(report)["pbdb_subset_sha256"]:
        raise ValueError("PBDB snapshot changed")
    stages = pd.read_csv(cfg["ics"])
    if not stages.old_ma.is_monotonic_decreasing or not stages.stage.is_unique:
        raise ValueError("Stage order or identity changed")
    genera, stats = sepkoski(cfg, stages)
    window = stages[stages.old_ma <= cfg["max_ma"]]
    pb = pd.read_csv(cfg["occurrences"])
    pb["bin"] = match_stages(pb, window)
    matched = pb[(pb.bin >= 0) & pb.genus.notna()]
    ranges = matched.groupby("genus").bin.agg(first="min", last="max")
    bivalves = genera[genera["class"] == "Bivalvia"]
    overlapping = bivalves[bivalves["last"] >= window.index.min()]
    shared = set(overlapping.genus) & set(ranges.index)
    stats.update(pbdb_eligible_occurrences=len(matched), pbdb_outside_or_straddling=(pb.bin < 0).sum(),
                 pbdb_covered_missing_genus=((pb.bin >= 0) & pb.genus.isna()).sum(),
                 pbdb_genus_names=len(ranges), sep_bivalve_names_in_window=overlapping.genus.nunique(),
                 shared_bivalve_name_strings=len(shared))
    obs = summarize(ranges, window, "PBDB bivalves")
    sampling = matched.groupby("bin").agg(collections=("collection_no", "nunique"),
                                          references=("reference_no", "nunique"),
                                          occurrences=("occurrence_no", "size"))
    obs[sampling.columns] = sampling.reindex(window.index, fill_value=0)
    frames = [summarize(genera, stages, "SEP inclusive"),
              summarize(genera[genera.strict], stages, "SEP strict"),
              summarize(bivalves, window, "SEP bivalves"), obs]
    out = pd.concat(frames)
    out.to_csv(run.folder / "intervals.csv", index=False, float_format="%.9g", lineterminator="\n")
    fig, axes = plt.subplots(3, 1, figsize=(10, 7), sharex=True, layout="constrained")
    for ax, pair in zip(axes[:2], [frames[:2], frames[2:]]):
        for i, frame in enumerate(pair):
            d = frame[(frame.old_ma <= cfg["max_ma"]) & frame.q.notna()]
            color = ["#365784", "#bb5e37"][i]
            ax.hlines(d.q, d.young_ma, d.old_ma, color=color, lw=2, label=d.source.iloc[0])
            ax.bar(d.young_ma, d.q_hi - d.q_lo, bottom=d.q_lo, width=d.duration_myr,
                   align="edge", color=color, alpha=.12, linewidth=0)
        ax.set_ylabel("Fraction ending")
        ax.legend(loc="upper right", fontsize=8)
    axes[0].set_title("Range endings among entrants • ICS 2026/06 • conditional 95% intervals")
    axes[2].bar(obs.young_ma, obs.collections, width=obs.duration_myr, align="edge", color="#377568")
    axes[2].set(xlim=(260, 0), ylabel="PBDB collections", xlabel="Age (Ma before present)")
    fig.savefig(run.folder / "ranges.png", dpi=160)
    inputs = [cfg[k] for k in ["ics", "raw", "harmonized", "crosswalk", "occurrences"]]
    run.finish(stats, inputs + [manifest, report], ["rdata"])


if __name__ == "__main__":
    main()
