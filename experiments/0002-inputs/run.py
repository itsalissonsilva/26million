"""Audit immutable downloads and produce a dated interval inventory."""
import gzip
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from rdflib import Graph, Namespace
from rdflib.namespace import OWL, SKOS, TIME

from src.records import Run, digest, events, read_json

RAW = Path("data/raw")
PROCESSED = Path("data/processed")


def ics_stages():
    graph = Graph().parse(RAW / "chart.ttl", format="turtle")
    ns = {name: Namespace(uri) for name, uri in graph.namespaces()}
    data = Namespace("https://data.stratigraphy.org/data/gts/")
    if "2026-06" not in map(str, graph.objects(None, OWL.versionInfo)):
        raise ValueError("Unexpected ICS version")
    rows = []
    for stage in graph.subjects(ns["gts"].rank, ns["rank"].Age):
        label = next((str(obj) for obj in graph.objects(stage, SKOS.prefLabel)
                      if obj.language == "en"), str(stage).rsplit("/", 1)[-1])
        row = dict(stage_id=str(stage), stage=label)
        for name, prop in [("old", TIME.hasBeginning), ("young", TIME.hasEnd)]:
            node = graph.value(stage, prop)
            row[name + "_ma"] = float(graph.value(node, data.inMYA))
            margin = graph.value(node, ns["schema"].marginOfError)
            row[name + "_margin_ma"] = float(margin) if margin is not None else None
        rows.append(row)
    stages = pd.DataFrame(rows).sort_values("old_ma", ascending=False).reset_index(drop=True)
    stages["duration_myr"] = stages.old_ma - stages.young_ma
    if not stages.duration_myr.gt(0).all() or not stages.stage_id.is_unique:
        raise ValueError("Invalid stage bounds or duplicate identifiers")
    # Adjacent matched boundaries share one identifier even when two margins are supplied.
    stages["old_boundary"] = "base:" + stages.stage
    stages["young_boundary"] = stages.old_boundary.shift(-1)
    discontinuity = stages.young_ma != stages.old_ma.shift(-1)
    stages.loc[discontinuity, "young_boundary"] = "top:" + stages.stage
    return stages


def main():
    run = Run("0002-inputs")
    manifest = read_json("data/manifests/downloads.json")
    paths = list(RAW / f for f in manifest)
    for path in paths:
        if digest(path) != manifest[path.name]["sha256"]:
            raise ValueError(f"Changed raw input {path}")
    event_paths = [s["file"] for s in read_json("data/manifests/events.json").values()]
    rs = events("data/processed/rs1984-events.csv")
    mb = events("data/processed/mb2014-events.csv")
    stages = ics_stages()
    stages.to_csv(PROCESSED / "ics-2026-06.csv", index=False, float_format="%.9g", lineterminator="\n")
    raw = rdata.read_rda(RAW / "sepkoski_raw.rda")["sepkoski_raw"]
    genera = rdata.read_rda(RAW / "sepkoski.rda")["sepkoski"]
    pb = pd.read_csv(RAW / "pbdb-bivalvia.csv", low_memory=False)
    refs = pd.read_csv(RAW / "pbdb-references.csv")
    intervals = pd.read_csv(RAW / "pbdb-intervals.csv")
    for d in [genera, pb]:
        if not (d.max_ma >= d.min_ma).all() or d.min_ma.min() < 0:
            raise ValueError("Invalid age range")
    if not pb.occurrence_no.is_unique or not refs.reference_no.is_unique:
        raise ValueError("Repeated PBDB record identifier")
    # Freeze the public fields required for replicating the range and sampling pilot.
    fields = ["occurrence_no", "collection_no", "reference_no", "genus", "max_ma", "min_ma"]
    snapshot = PROCESSED / "pbdb-bivalvia-2026-12-12.csv.gz"
    payload = pb[fields].to_csv(index=False, lineterminator="\n").encode("utf-8")
    snapshot.write_bytes(gzip.compress(payload, compresslevel=6, mtime=0))
    spans = pb.max_ma - pb.min_ma
    labels = set(genera.interval_max) | set(genera.interval_min)
    stats = dict(
        rs_events=len(rs), mb_events=len(mb), ics_ages=len(stages),
        ics_internal_gaps_or_overlaps=int(stages.young_boundary.str.startswith("top:").sum() - 1),
        pbdb_intervals=len(intervals), pbdb_occurrences=len(pb), pbdb_subset_sha256=digest(snapshot),
        pbdb_collections=pb.collection_no.nunique(), pbdb_reference_rows=len(refs),
        pbdb_referenced_ids=pb.reference_no.nunique(),
        pbdb_unmatched_references=len(set(pb.reference_no) - set(refs.reference_no)),
        pbdb_genus_labels=pb.genus.nunique(), pbdb_missing_genus=pb.genus.isna().sum(),
        pbdb_older_than_260_bound=(pb.max_ma > 260).sum(),
        pbdb_span_myr_quantiles=dict(zip(["q25", "median", "q75"], spans.quantile([.25, .5, .75]))),
        sep_raw_rows=len(raw), sep_harmonized_rows=len(genera),
        sep_raw_missing_LOS=raw.LOS.isna().sum(), sep_ranges_to_zero=(genera.min_ma == 0).sum(),
        sep_genus_labels=genera.genus.nunique(), sep_unmatched_stage_labels=sorted(labels-set(stages.stage)),
        sep_raw_taxonomy_matches_in_order=raw.iloc[:, :4].equals(genera.iloc[:, :4]),
        sep_code_rows=len(pd.read_csv(RAW / "interval_table.csv")),
    )
    # Count each collection once in each overlapping bin. A collection may touch several bins.
    coverage = []
    for lo in range(0, 260, 10):
        part = pb[(pb.max_ma > lo) & (pb.min_ma < lo + 10)]
        coverage.append(dict(young_ma=lo, old_ma=lo+10, occurrences=len(part),
                             collections=part.collection_no.nunique(), references=part.reference_no.nunique()))
    coverage = pd.DataFrame(coverage)
    coverage.to_csv(run.folder / "pbdb-coverage.csv", index=False)
    fig, axes = plt.subplots(2, 1, figsize=(9, 5), layout="constrained")
    for i, (label, values) in enumerate([("Harland", rs.harland_age_ma), ("Odin", rs.odin_age_ma),
                                        ("GTS2012", mb.age_ma)]):
        axes[0].scatter(values, np.full(len(values), i), marker="|", s=175)
    axes[0].set(yticks=[0, 1, 2], yticklabels=["Harland", "Odin", "GTS2012"], ylim=(-.5, 2.5),
                xlim=(540, 0), title="Published event proxies • 1984 families and 2014 genera")
    axes[1].bar(coverage.young_ma + 5, coverage.collections, width=9.5, color="#2a7378")
    axes[1].set(xlim=(260, 0), ylabel="Collections", xlabel="Age (Ma before present)",
                title="PBDB marine bivalves • collections overlapping each 10 Myr bin")
    axes[0].set_xlabel("Published age (Ma before present)")
    fig.savefig(run.folder / "coverage.png", dpi=160)
    run.finish(stats, [*paths, *event_paths, "data/manifests/events.json",
                       "data/manifests/downloads.json", run.config["sources"]], ["rdflib", "rdata"])


if __name__ == "__main__":
    main()
