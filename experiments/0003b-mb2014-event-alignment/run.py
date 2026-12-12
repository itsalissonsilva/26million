"""Check the published 2014 event alignment, including separate search diagnostics."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binom

from src.periods import best_hits, exposure, grid, monte_carlo, residuals, uniform_events
from src.records import Run, events


def main():
    run = Run("0003b-mb2014-event-alignment")
    cfg = run.config
    period, phase, radius = (cfg[k] for k in ["period_myr", "phase_ma", "half_width_myr"])
    table = events(cfg["input"])
    table["offset_myr"] = residuals(table.age_ma, period, phase)
    table["hit"] = table.offset_myr.abs() <= radius + 1e-12
    table.to_csv(run.folder / "alignment.csv", index=False)
    window = cfg["post_cambrian_window_ma"]
    main_set = table[table.event_group != "cambrian"]
    metrics = {}
    for key, sample, limits in [
        ("post_cambrian", main_set, window),
        ("all", table, cfg["full_window_ma"]),
        ("without_big_five", main_set[main_set.event_group != "big_five"], window),
    ]:
        if not sample.age_ma.between(*limits).all():
            raise ValueError("Event outside the analysis window")
        hits = sample.hit.sum()
        q = exposure(limits, period, phase, radius)
        metrics[key] = dict(n=len(sample), hits=hits, finite_coverage=q,
                            binomial_finite=binom.sf(hits - 1, len(sample), q),
                            binomial_paper_coverage=binom.sf(hits - 1, len(sample),
                                                            cfg["reported_coverage"]))
    periods = np.unique(np.append(grid(cfg["look_elsewhere_grid_myr"]), period))
    n = len(main_set)
    q = 2 * radius / periods
    def score(counts):
        # Only a ranking statistic. Simulation handles edge effects and fitted phase.
        return (counts - n * q) / np.sqrt(n * q * (1 - q))

    observed = best_hits(main_set.age_ma.to_numpy(), periods, radius)
    j = np.flatnonzero(periods == period)[0]
    rng = np.random.default_rng(cfg["seed"])
    null = np.empty((cfg["simulations"], 2))
    for start in range(0, len(null), cfg["batch_size"]):
        batch = null[start:start + cfg["batch_size"]]
        times = uniform_events(rng, n, window, len(batch))
        hits = best_hits(times, periods, radius)
        batch[:, 0] = hits[:, j]
        batch[:, 1] = score(hits).max(axis=1)
    metrics["phase_search"] = dict(best_hits=observed[j], **monte_carlo(null[:, 0], observed[j]))
    metrics["period_phase_search"] = dict(
        best_period_myr=periods[score(observed).argmax()], max_score=score(observed).max(),
        **monte_carlo(null[:, 1], score(observed).max()))
    pd.DataFrame(dict(period_myr=periods, best_hits=observed, score=score(observed))).to_csv(
        run.folder / "search.csv", index=False)
    fig, ax = plt.subplots(figsize=(9, 4), layout="constrained")
    ax.axhspan(-radius, radius, color="#cbe9de", label="Published hit window")
    for group, rows in table.groupby("event_group"):
        ax.scatter(rows.age_ma, rows.offset_myr, label=group.replace("_", " ").capitalize(), s=32)
    ax.set(xlabel="Published interval age (Ma before present, GTS2012)",
           ylabel="Signed offset (Myr)", title="2014 marked intervals • 27.16 Myr spacing, 9.5 Ma phase",
           xlim=(535, 0), ylim=(-14, 14))
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, fontsize=8)
    fig.savefig(run.folder / "alignment.png", dpi=160)
    run.finish(metrics, [cfg["input"], "data/manifests/events.json"])


if __name__ == "__main__":
    main()
