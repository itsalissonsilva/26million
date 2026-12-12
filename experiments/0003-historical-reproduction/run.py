"""Reconstruct the Table 2 fit and assess alternative event-only nulls."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.periods import circular, grid, least_squares, monte_carlo, residuals, uniform_events
from src.records import Run, events


def simulate(ages, periods, config, gap, rng):
    n = config["simulations"]
    batch = config["batch_size"]
    target = config["target_myr"]
    j = np.flatnonzero(periods == target)[0]
    draws = np.empty((n, 3))
    for start in range(0, n, batch):
        part = draws[start:start + batch]
        times = uniform_events(rng, len(ages), config["window_ma"]["harland"], len(part), gap)
        r, _ = circular(times, periods)
        part[:, 0] = r[:, j]
        part[:, 1] = r.max(axis=1)
        part[:, 2] = least_squares(times, target)[1]
    r, _ = circular(ages, periods)
    return {
        "local_R": monte_carlo(draws[:, 0], r[j]),
        "global_R": monte_carlo(draws[:, 1], r.max()),
        "local_SD": monte_carlo(-draws[:, 2], -least_squares(ages, target)[1]),
        "global_R_95th_percentile": np.quantile(draws[:, 1], 0.95),
    }


def main():
    run = Run("0003-historical-reproduction")
    cfg = run.config
    table = events(cfg["input"])
    target = cfg["target_myr"]
    periods = grid(cfg["grid_myr"])
    rng = np.random.default_rng(cfg["seed"])
    j = np.flatnonzero(periods == target)[0]
    spectra, influence, metrics = [], [], {}
    fig, axes = plt.subplots(2, 1, figsize=(8, 6), sharex=True, layout="constrained")
    for scale, report in cfg["reported_fit"].items():
        ages = table[scale + "_age_ma"].to_numpy()
        predicted = table[scale + "_predicted_ma"].to_numpy()
        if not np.all(np.diff(ages) > 0):
            raise ValueError("Event order changed")
        np.testing.assert_allclose(ages - predicted, residuals(ages, target, report["phase_ma"]))
        phase, sd = np.array([least_squares(ages, p) for p in periods]).T
        r, angle = circular(ages, periods)
        printed_sd = np.std(ages - predicted, ddof=1)
        spectra.append(pd.DataFrame(dict(scale=scale, period_myr=periods, phase_ls_ma=phase,
                                          sample_sd_myr=sd, sd_fraction=sd / periods,
                                          R=r, phase_R_ma=angle)))
        for i, event in enumerate(table.event_id):
            subset = np.delete(ages, i)
            reduced_r, _ = circular(subset, periods)
            influence.append(dict(scale=scale, omitted=event, R_at_target=reduced_r[j],
                                  max_R=reduced_r.max(), best_period_myr=periods[reduced_r.argmax()],
                                  sd_at_target_myr=least_squares(subset, target)[1]))
        metrics[scale] = {
            "n": len(ages), "reported_sd_myr": report["sd_myr"],
            "printed_predictions_sd_myr": printed_sd,
            "within_0.01_myr": abs(printed_sd - report["sd_myr"]) <= 0.01,
            "target_ls_phase_ma": phase[j], "target_ls_sd_myr": sd[j],
            "target_R": r[j], "target_R_phase_ma": angle[j],
            "max_R_period_myr": periods[r.argmax()], "max_R": r.max(),
            "min_raw_sd_period_myr": periods[sd.argmin()],
            "min_fractional_sd_period_myr": periods[(sd / periods).argmin()],
        }
        axes[0].plot(periods, sd / periods, label=scale.title())
        axes[1].plot(periods, r, label=scale.title())
    ages = table.harland_age_ma.to_numpy()
    metrics["harland_event_only_nulls"] = {
        label: simulate(ages, periods, cfg, gap, rng)
        for label, gap in [("uniform", 0), ("incompatible_gap_stress_only", cfg["minimum_gap_myr"]),
                           ("alternative_gap", cfg["alternative_gap_myr"])]
    }
    axes[0].set(title="1984 family peaks • 12 events on each historical scale",
                ylabel="Residual SD / period\n(lower fits better)")
    axes[0].legend(ncol=2)
    axes[1].set(xlabel="Trial period (Myr)", ylabel="Mean resultant length R", ylim=(0, 1))
    for ax in axes:
        ax.axvline(target, ls=":", color="0.35")
        ax.grid(axis="y", alpha=0.2)
    fig.savefig(run.folder / "search.png", dpi=160)
    pd.concat(spectra).to_csv(run.folder / "search.csv", index=False)
    pd.DataFrame(influence).to_csv(run.folder / "influence.csv", index=False)
    run.finish(metrics, [cfg["input"], "data/manifests/events.json"])


if __name__ == "__main__":
    main()
