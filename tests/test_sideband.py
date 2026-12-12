from importlib import import_module
import numpy as np
import pytest

mix=import_module("experiments.0011-sideband.run")


def test_sideband_pair():
    t=np.arange(4001.)
    x=1+.04*(1+.5*np.cos(2*np.pi*t/200))*np.cos(2*np.pi*t/25)
    cfg=dict(length_myr=4000,padding=131072,spacing_myr=1,orders=[-1,0,1],vertical_multiple=4)
    rows,*_=mix.diagnose(cfg,"toy","reference",t,x,.01,.005,1.)
    assert rows[0]["predicted_myr"]==pytest.approx(1/.035)
    np.testing.assert_allclose([r["fraction"] for r in rows],[.01,.04,.01],atol=1e-10)
    assert abs(rows[0]["offset_bins"])<.02
