"""Ages are Ma before present. The last axis indexes events."""
import numpy as np
from scipy.stats import binomtest


def grid(spec):
    return np.arange(spec["min"], spec["max"] + 1, spec["step"], dtype=float)


def residuals(ages, period, phase):
    """Signed observed minus predicted, half-open at +P/2."""
    return (np.asarray(ages) - phase + period / 2) % period - period / 2


def circular(ages, periods):
    """Mean resultant length and age of its maximum, modulo each period."""
    periods = np.atleast_1d(periods)
    angles = np.asarray(ages)[..., None, :] * (2 * np.pi / periods[:, None])
    z = np.exp(1j * angles).mean(axis=-1)
    phase = (np.angle(z) / (2 * np.pi) * periods) % periods
    return np.abs(z), np.where(np.abs(z) < 1e-12, np.nan, phase)


def least_squares(ages, period):
    """Exact wrapped least-squares fit by trying each cut of the phase circle.

    For each cut, unwrap the smaller phases by adding P. The arithmetic mean
    then minimizes squared residuals. The global minimizer has a consistent
    nearest-peak assignment. Return phase and sample SD, as in Table 2.
    """
    phases = np.sort(np.asarray(ages) % period, axis=-1)
    n = phases.shape[-1]
    if n < 2 or period <= 0 or not np.isfinite(phases).all():
        raise ValueError("Need a positive period and at least two finite ages")
    cuts = np.arange(n)
    prefix = np.cumsum(phases, axis=-1) - phases
    means = (phases.sum(axis=-1, keepdims=True) + cuts * period) / n
    sums_sq = (phases**2).sum(axis=-1, keepdims=True) + 2 * period * prefix + cuts * period**2
    errors = np.maximum(0, sums_sq - n * means**2)
    best = errors.argmin(axis=-1, keepdims=True)
    phase = np.take_along_axis(means, best, axis=-1)[..., 0] % period
    sd = np.std(residuals(ages, period, phase[..., None]), axis=-1, ddof=1)
    return phase, sd


def uniform_events(rng, n, window, size, min_gap=0):
    lo, hi = window
    upper = hi - (n - 1) * min_gap
    if upper <= lo or min_gap < 0:
        raise ValueError("Window and gap are incompatible")
    draws = rng.uniform(lo, upper, (size, n))
    return np.sort(draws, axis=1) + min_gap * np.arange(n)


def monte_carlo(null, observed):
    """One-sided test. Include ties, including near ties from floating-point sums."""
    null = np.asarray(null)
    if null.ndim != 1 or not np.isfinite(null).all() or not np.isfinite(observed):
        raise ValueError("Expected finite scalar test statistics")
    hits = int(np.count_nonzero(null >= observed - 1e-12))
    n = len(null)
    ci = binomtest(hits, n).proportion_ci(0.95, method="exact")
    return {"exceedances": hits, "B": n, "p_plus_one": (1 + hits) / (1 + n),
            "mc_95": [ci.low, ci.high]}


def exposure(window, period, phase, radius):
    """Fraction of a finite age window inside the periodic acceptance bands."""
    lo, hi = window
    if hi <= lo or not 0 <= 2 * radius <= period:
        raise ValueError("Invalid window or overlapping bands")
    k = np.arange(np.floor((lo - phase) / period), np.ceil((hi - phase) / period) + 1)
    centers = phase + period * k
    lengths = np.minimum(centers + radius, hi) - np.maximum(centers - radius, lo)
    return np.maximum(lengths, 0).sum() / (hi - lo)


def best_hits(ages, periods, radius):
    """Maximize hits over continuous phase, testing arcs starting at each datum."""
    periods = np.atleast_1d(periods)
    if np.any(periods <= 2 * radius):
        raise ValueError("Each window must be narrower than its period")
    phases = np.sort(np.asarray(ages)[..., None, :] % periods[:, None], axis=-1)
    n = phases.shape[-1]
    loop = np.concatenate((phases, phases + periods[:, None]), axis=-1)
    best = np.ones(phases.shape[:-1], dtype=int)
    for offset in range(1, n):
        can_fit = (loop[..., offset:offset+n] - phases).min(axis=-1) <= 2 * radius + 1e-12
        if not can_fit.any():
            break
        best[can_fit] = offset + 1
    return best
