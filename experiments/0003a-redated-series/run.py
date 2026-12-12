"""Recompute the 2015 marine and crater circular peak positions."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.signal import find_peaks

from src.periods import circular
from src.records import Run, digest


def main():
    run = Run("0003a-redated-series")
    cfg = run.config
    if digest(cfg["input"]) != cfg["sha256"]:
        raise ValueError("Changed input table")
    data = pd.read_csv(cfg["input"])
    if not data.event_id.is_unique or data.age_ma.isna().any():
        raise ValueError("Missing age or duplicate event ID")
    step = cfg["step_myr"]
    periods = np.arange(cfg["period_min_myr"], cfg["period_max_myr"] + step / 2, step)
    impacts = data[data.event_type == "impact"]
    marine = data[data.event_type == "marine_extinction"]
    selected = marine[marine.selection == "included"]
    if (len(impacts), len(selected), len(marine)) != (37, 8, 10):
        raise ValueError("Unexpected sample sizes")
    metrics, spectra = {}, []
    fig, axes = plt.subplots(2, 1, figsize=(8, 5), layout="constrained", sharex=True)
    for key, sample, ax in [("impact", impacts, axes[0]), ("marine_extinction", selected, axes[1]),
                            ("including_potential", marine, axes[1])]:
        r, phase = circular(sample.age_ma.to_numpy(), periods)
        target = cfg["targets_myr"][sample.event_type.iloc[0]]
        peaks = find_peaks(r)[0]
        k = peaks[np.argmin(abs(periods[peaks] - target))]
        j = np.argmin(abs(periods - target))
        metrics[key] = dict(n=len(sample), nearest_peak_myr=periods[k], nearest_peak_R=r[k],
                            phase_at_peak_ma=phase[k], target_myr=target, phase_at_target_ma=phase[j],
                            global_max_myr=periods[r.argmax()], global_max_R=r.max())
        spectra.append(pd.DataFrame(dict(sample=key, period_myr=periods, R=r, phase_ma=phase)))
        ax.plot(periods, r, label=key.replace("_", " ").capitalize() + f" (n={len(sample)})")
        if key != "including_potential":
            ax.axvline(target, ls=":", color="0.4")
        ax.set_ylabel("Resultant R")
        ax.legend(fontsize=8)
    axes[0].set_title("Rampino & Caldeira (2015) • published ages and reference periods")
    axes[1].set_xlabel("Trial period (Myr)")
    fig.savefig(run.folder / "spectra.png", dpi=160)
    pd.concat(spectra).to_csv(run.folder / "spectra.csv", index=False, float_format="%.8g")
    run.finish(metrics, [cfg["input"]])


if __name__ == "__main__":
    main()
