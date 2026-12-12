"""Descriptive range-through accounting with stages indexed oldest first."""
import numpy as np
import pandas as pd
from scipy.stats import binomtest


def match_stages(occ, stages):
    """Map a positive-width age range only if wholly contained in one stage."""
    old = occ.max_ma.to_numpy()
    young = occ.min_ma.to_numpy()
    assigned = np.full(len(occ), -1, dtype=int)
    for i, stage in stages.iterrows():
        covered = (old <= stage.old_ma) & (young >= stage.young_ma) & (young < old)
        if np.any(covered & (assigned >= 0)):
            raise ValueError("Overlapping stages require an explicit chronology decision")
        assigned[covered] = i
    return assigned


def summarize(ranges, stages, name):
    """First/last are stage indices. Censor the final sampled stage of each series."""
    first, last = ranges["first"].to_numpy(), ranges["last"].to_numpy()
    if not len(first) or not (np.isfinite(first) & np.isfinite(last) & (first <= last)).all():
        raise ValueError("Missing or reversed ranges")
    results = []
    for i, stage in stages.iterrows():
        starts, ends = first == i, last == i
        at_risk = (first < i) & (last >= i)
        n = int(at_risk.sum())
        d = int((at_risk & ends).sum())
        row = dict(source=name, stage_id=stage.stage_id, stage=stage.stage, old_ma=stage.old_ma,
                   young_ma=stage.young_ma, duration_myr=stage.duration_myr,
                   risk=n, first_records=int(starts.sum()), single_stage=int((starts & ends).sum()),
                   range_through=n + int(starts.sum()), terminal_censored=i >= last.max())
        if i < last.max():
            row.update(entrant_endings=d, all_last_records=int(ends.sum()))
            if n:
                q = d / n
                ci = binomtest(d, n).proportion_ci()
                row.update(q=q, q_lo=ci.low, q_hi=ci.high,
                           hazard_per_myr=-np.log1p(-q) / stage.duration_myr if d < n else np.nan)
        results.append(row)
    return pd.DataFrame(results, index=stages.index)
