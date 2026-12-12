import pandas as pd
import pytest

from src.ranges import match_stages, summarize


def stages():
    return pd.DataFrame(dict(stage_id=list("abc"), stage=list("ABC"), old_ma=[30, 20, 5],
                             young_ma=[20, 5, 0], duration_myr=[10, 15, 5]))


def test_risk_before_origination_and_boundary_censoring():
    ranges = pd.DataFrame(dict(first=[0, 0, 1, 1], last=[1, 2, 1, 2]))
    series = summarize(ranges, stages(), "fixture")
    assert series.risk.tolist() == [0, 2, 2]
    assert series.range_through.tolist() == [2, 4, 2]
    assert series.single_stage.tolist() == [0, 1, 0]
    assert series.loc[1, "q"] == .5
    assert series.loc[1, "hazard_per_myr"] == pytest.approx(.69314718056 / 15)
    assert pd.isna(series.loc[2, "q"])
    with pytest.raises(ValueError):
        summarize(pd.DataFrame(dict(first=[2], last=[1])), stages(), "invalid")


def test_interval_containment_and_shared_boundary():
    obs = pd.DataFrame(dict(max_ma=[30, 20, 21, 5, 5], min_ma=[20, 13, 9, 5, 0]))
    assert match_stages(obs, stages()).tolist() == [0, 1, -1, -1, 2]
