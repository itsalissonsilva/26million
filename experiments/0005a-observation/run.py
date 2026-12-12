"""Test coverage and the consequence of a documented discrepancy between two ICS files."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.observation import brackets, pooled
from src.ranges import match_stages, summarize
from src.records import Run, digest, read_json


def census(occ, stages, name, draws=None):
    matched = occ.assign(bin=match_stages(occ, stages))
    matched = matched[(matched.bin >= 0) & matched.genus.notna()]
    grouped = matched.groupby("genus").bin
    ranges = grouped.agg(first="min", last="max")
    table = summarize(ranges, stages, "PBDB bivalves")
    table["collections"] = matched.groupby("bin").collection_no.nunique().reindex(stages.index, fill_value=0)
    table["occurrences"] = matched.groupby("bin").size().reindex(stages.index, fill_value=0)
    table["calibration"] = name
    if draws is None:
        return table, ranges, {}
    x = pd.crosstab(matched.genus, matched.bin).reindex(columns=stages.index, fill_value=0).to_numpy() > 0
    if len(x) != draws.shape[1]:
        raise ValueError("Genus count mismatch")
    stats = {}
    sampled = table.collections.to_numpy() > 0
    for tag, mask in brackets(x).items():
        stats[tag] = pooled(x, mask, draws)
        stats[tag + "_sampled"] = pooled(x, mask & sampled, draws)
        n = mask.sum(axis=0)
        m = (mask & x).sum(axis=0)
        table[tag + "_eligible"] = n
        table[tag + "_present"] = m
        table[tag + "_fraction"] = np.divide(m, n, out=np.full(n.shape, np.nan), where=n > 0)
    return table, ranges, stats


def main():
    run = Run("0005a-observation")
    cfg = run.config
    pilot = read_json(cfg["pilot"])
    manifest = "results/0005-ranges/manifest.json"
    hashes = read_json(manifest)["input_and_code_sha256"]
    inputs = [pilot[k] for k in ["ics", "crosswalk", "occurrences"]]
    for path in [*inputs, cfg["pilot"]]:
        if digest(path) != hashes[path]:
            raise ValueError(f"Input drift in {path}")
    baseline = pd.read_csv(cfg["baseline"])
    sep = baseline[baseline.source == "SEP inclusive"].copy()
    key = pd.read_csv(pilot["crosswalk"])
    single = set(key.loc[key.interval_max == key.interval_min, "interval_max"])
    if "Late Pleistocene" in single:
        single.add("UpperPleistocene")
    sep["one_stage_code"] = sep.stage.isin(single)
    unavailable = sep[~sep.one_stage_code]
    strict = baseline[(baseline.source == "SEP strict") & baseline.stage.isin(unavailable.stage)]
    if strict.entrant_endings.sum() != 0:
        raise ValueError("Unexpected strict ending without single-stage code")
    sep[["stage", "old_ma", "young_ma", "one_stage_code", "entrant_endings"]].to_csv(
        run.folder / "resolution.csv", index=False)
    stats = dict(stages_without_single_code=unavailable.stage.tolist(),
                 endings_without_single_code=unavailable.entrant_endings.sum(),
                 all_inclusive_endings=sep.entrant_endings.sum())
    stages = pd.read_csv(pilot["ics"])
    stages = stages[stages.old_ma <= pilot["max_ma"]].copy()
    occ = pd.read_csv(pilot["occurrences"])
    original = baseline[baseline.source == "PBDB bivalves"].reset_index(drop=True)
    n = int(original.first_records.sum())
    draws = np.random.default_rng(cfg["seed"]).integers(n, size=(cfg["resamples"], n))
    table, before, detail = census(occ, stages, "RDF", draws)
    stats.update(detail)
    for field in ["risk", "first_records", "entrant_endings", "range_through", "collections", "occurrences"]:
        np.testing.assert_equal(table[field].to_numpy(), original[field].to_numpy())
    idx = stages.index[stages.stage == "Aquitanian"].item()
    base = cfg["alternative_aquitanian_base_ma"]
    if stages.loc[idx-1, "young_ma"] != base or stages.loc[idx, "old_ma"] != 23.03:
        raise ValueError("Recheck discrepancy")
    stages.loc[idx, "old_ma"] = base
    stages.loc[idx, "duration_myr"] = base - stages.loc[idx, "young_ma"]
    alt, after, _ = census(occ, stages, "PDF")
    common = before.index.intersection(after.index)
    stats["alternative"] = dict(extra_occurrences=alt.occurrences.sum()-table.occurrences.sum(),
                                aquitanian_collections=alt.loc[idx, "collections"],
                                new_names=len(after.index.difference(before.index)),
                                lost_names=len(before.index.difference(after.index)),
                                changed_last=(before.loc[common, "last"] != after.loc[common, "last"]).sum(),
                                changed_first=(before.loc[common, "first"] != after.loc[common, "first"]).sum())
    pd.concat([table, alt]).to_csv(run.folder / "audit.csv", index=False, float_format="%.9g")
    fig, axes = plt.subplots(2, 1, figsize=(10, 6), layout="constrained")
    for tag, label, color in [("interior", "Earlier and later", "#26547c"),
                              ("adjacent", "Both neighbors", "#ba541f")]:
        axes[0].hlines(table[tag + "_fraction"], table.young_ma, table.old_ma,
                       color=color, lw=2.5, label=label)
    axes[0].set(xlim=(260, 0), ylim=(-.03, 1.06), ylabel="Fraction present",
                title="PBDB marine bivalves recorded on both sides of a stage • ICS 2026/06 RDF")
    axes[0].legend(loc="lower left", ncol=2, fontsize=8)
    for series, label, color, ls in [(table, "RDF • 23.03 Ma", "#26547c", "-"),
                                     (alt, "PDF • 23.04 Ma", "#ba541f", "--")]:
        part = series[(series.young_ma < 34) & (series.old_ma > 12)]
        axes[1].hlines(part.occurrences, part.young_ma, part.old_ma, lw=3,
                       label=label, color=color, linestyles=ls)
    axes[1].set(xlim=(34, 12), ylabel="Assigned occurrences", xlabel="Age (Ma before present)",
                title="Containment sensitivity to the base of the Aquitanian")
    axes[1].legend(fontsize=8)
    fig.savefig(run.folder / "audit.png", dpi=160)
    run.finish(stats, [*inputs, cfg["pilot"], cfg["baseline"], manifest])


if __name__ == "__main__":
    main()
