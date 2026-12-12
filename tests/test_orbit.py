import numpy as np
import pytest
from src.orbit import solar_draws, initial, integrate, invariants, SmoothField, roots, summarize
from src.records import read_json


def test_roots_and_solar_sign():
    assert np.allclose(roots(np.arange(5.), np.array([1,0,-1,1,2])), [1,2.5])
    cfg=read_json("configs/0008-galactic-orbits.json")
    d=solar_draws(cfg).iloc[:2]
    p,v=initial(d)
    assert np.all(p[2]>0) and np.all(v[2]<0) and np.all(v[1]<0) and np.all(v[0]>0)
    field=SmoothField(cfg,d)
    t,s=integrate(field,d,500,.25)
    assert invariants(field,s)["fractional_Lz_change"]<1e-10
    rows,_=summarize(t,s,500,[26,27])
    assert 1 < rows.recent[0] < 4
    assert 30 < rows.gap[0] < 60
    assert rows.vertical_myr[0]==pytest.approx(2*rows.gap[0])
    assert 100 < rows.radial_myr[0] < 250
    assert 170 < rows.azimuth_myr[0] < 300
