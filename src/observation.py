"""Diagnostics for gaps within observed ranges. Columns run from old to young."""
import numpy as np


def brackets(presence):
    x = np.asarray(presence, dtype=bool)
    if x.ndim != 2 or x.shape[1] < 3:
        raise ValueError("Need histories over at least three intervals")
    interior = np.zeros_like(x)
    before = np.logical_or.accumulate(x, axis=1)
    after = np.logical_or.accumulate(x[:, ::-1], axis=1)[:, ::-1]
    interior[:, 1:-1] = before[:, :-2] & after[:, 2:]
    adjacent = np.zeros_like(x)
    adjacent[:, 1:-1] = x[:, :-2] & x[:, 2:]
    return {"interior": interior, "adjacent": adjacent}


def pooled(x, eligible, indices):
    denom = eligible.sum(axis=1)
    numer = (x & eligible).sum(axis=1)
    if not denom.sum():
        raise ValueError("No bracketed observations")
    counts = denom[indices].sum(axis=1)
    if not counts.min():
        raise ValueError("Empty bootstrap denominator")
    draws = numer[indices].sum(axis=1) / counts
    lo, hi = np.quantile(draws, [.025, .975])
    return dict(present=numer.sum(), eligible=denom.sum(),
                fraction=numer.sum()/denom.sum(), lo=lo, hi=hi)
