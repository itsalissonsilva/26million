"""Stress-test a fixed-count event search under prespecified observation models."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binomtest, truncnorm

from src.periods import circular, uniform_events
from src.records import Run


def shared_warp(ages, lo, hi, shift):
    """A common sinusoidal calibration shift with fixed window endpoints."""
    if np.any(abs(shift) >= (hi - lo) / np.pi):
        raise ValueError("Warp can reverse age ordering")
    return ages + shift * np.sin(np.pi * (ages - lo) / (hi - lo))


def peaks(magnitudes):
    padded = np.pad(np.asarray(magnitudes, dtype=float), ((0, 0), (1, 1)), constant_values=-np.inf)
    return (magnitudes > padded[:, :-2]) & (magnitudes > padded[:, 2:])


def stage_samples(rng, cfg, correlated):
    stages = pd.read_csv(cfg["input"])
    lo, hi = cfg["window_ma"]
    stages = stages[stages.young_ma.between(lo, hi)]
    times = stages.young_ma.to_numpy()
    duration = stages.duration_myr.to_numpy()
    n, total = cfg["n"], cfg["simulations"]
    output = np.empty((total, n))
    accepted = generated = taken = 0
    while taken < total:
        if generated >= total * 1000:
            raise RuntimeError("Too few realizations with the required peak count")
        z = rng.normal(size=(2000, len(stages)))
        if correlated:
            for i in range(1, len(stages)):
                z[:, i] = 0.65 * z[:, i-1] + np.sqrt(1 - 0.65**2) * z[:, i]
        effort = np.exp(-(times - lo) / 200) if correlated else 1
        counts = rng.poisson(5 * duration * effort * np.exp(0.6 * z))
        selected = peaks(counts)
        valid = selected[selected.sum(axis=1) == n]
        generated += len(z)
        accepted += len(valid)
        use = min(total - taken, len(valid))
        ages = times[np.nonzero(valid[:use])[1]].reshape(use, n)
        if correlated:
            ages = shared_warp(ages, lo, hi, rng.uniform(-2, 2, (use, 1)))
        output[taken:taken+use] = ages
        taken += use
    return output, accepted / generated


def inject(rng, shape, limits, period, amplitude, jitter=0, change=False):
    """Rejection sample exactly N events per random phase in a bounded window."""
    lo, hi = limits
    phase = rng.uniform(0, period, (shape[0], 1))
    ages = np.empty(shape)
    pending = np.ones(shape, dtype=bool)
    while pending.any():
        t = rng.uniform(lo, hi, shape)
        offset = (t > (lo + hi) / 2) * period / 4 if change else 0
        density = 1 + amplitude * np.cos(2 * np.pi * (t - phase - offset) / period)
        keep = pending & (rng.uniform(0, 1 + amplitude, shape) < density)
        ages[keep] = t[keep]
        pending[keep] = False
    if jitter:
        ages = truncnorm.rvs((lo-ages)/jitter, (hi-ages)/jitter, loc=ages,
                             scale=jitter, random_state=rng)
    return ages


def scan(ages, periods, batch):
    top = np.empty(len(ages))
    winner = np.empty(len(ages))
    for start in range(0, len(ages), batch):
        section = slice(start, start + batch)
        r, _ = circular(ages[section], periods)
        top[section] = r.max(axis=1)
        winner[section] = periods[r.argmax(axis=1)]
    return top, winner


def rate(indicator, name):
    ci = binomtest(int(indicator.sum()), len(indicator)).proportion_ci()
    return {name: indicator.mean(), name + "_lo": ci.low, name + "_hi": ci.high}


def main():
    run = Run("0004-calibration")
    cfg = run.config
    rng = np.random.default_rng(cfg["seed"])
    n, size, batch = cfg["n"], cfg["simulations"], cfg["batch_size"]
    limits = cfg["window_ma"]
    lo, hi = limits
    start, stop, step = cfg["frequency"]
    periods = 1 / np.arange(start, stop + step/2, step)
    reference, _ = scan(uniform_events(rng, n, limits, size), periods, batch)
    critical = np.quantile(reference, 1 - cfg["alpha"], method="higher")
    rows = []

    def assess(model, ages, true_period=None, yield_fraction=1):
        top, winner = scan(ages, periods, batch)
        rejects = top > critical
        row = dict(model=model, simulations=size, **rate(rejects, "rejection"),
                   peak_count_yield=yield_fraction, median_max_R=np.median(top))
        if true_period is not None:
            recovered = np.abs(winner / true_period - 1) <= .05
            row.update(rate(recovered, "recovered"))
            row.update(rate(rejects & recovered, "detected_and_recovered"))
        rows.append(row)

    assess("Uniform check", uniform_events(rng, n, limits, size))
    if not .04 <= rows[0]["rejection"] <= .06:
        raise ValueError("Check null calibration")
    u = rng.random((size, n))
    assess("Observation trend", lo - 100 * np.log(1 - u * (1 - np.exp(-(hi-lo)/100))))
    centers = np.repeat(rng.uniform(lo, hi, (size, 4)), 3, axis=1)
    clustered = truncnorm.rvs((lo-centers)/3, (hi-centers)/3, loc=centers, scale=3, random_state=rng)
    assess("Four clusters", clustered)
    assess("4 Myr gap", uniform_events(rng, n, limits, size, 4))
    for correlated, label in [(False, "Stage maxima"), (True, "Correlated stages + trend + warp")]:
        sample, fraction = stage_samples(rng, cfg, correlated)
        assess(label, sample, yield_fraction=fraction)
    for p, amp, jitter, change in [(26, .5, 0, False), (26, .95, 0, False), (40, .95, 0, False),
                                  (26, .95, 3, False), (26, .95, 0, True)]:
        extra = " + 3 Myr scatter" if jitter else " + phase shift" if change else ""
        label = f"{p} Myr, amplitude {amp}{extra}"
        sample = inject(rng, (size, n), limits, p, amp, jitter, change)
        assess(label, sample, p)
    df = pd.DataFrame(rows)
    df.to_csv(run.folder / "calibration.csv", index=False)
    fig, ax = plt.subplots(figsize=(9, 5), layout="constrained")
    errors = [df.rejection - df.rejection_lo, df.rejection_hi - df.rejection]
    ax.barh(df.model, df.rejection, xerr=errors, color=["#526b83"] * 6 + ["#208478"] * 5)
    ax.axvline(cfg["alpha"], ls=":", color="black", label="Nominal 5%")
    ax.invert_yaxis()
    ax.set(xlabel="Fraction exceeding the uniform threshold (95% binomial intervals)",
           title="12-event simulation • nonperiodic controls above, injections below")
    ax.legend()
    fig.savefig(run.folder / "calibration.png", dpi=160)
    run.finish(dict(critical_R=critical, trial_frequencies=len(periods),
                    rejection_rates=dict(zip(df.model, df.rejection))), [cfg["input"]])


if __name__ == "__main__":
    main()
