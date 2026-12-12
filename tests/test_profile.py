from importlib import import_module
import numpy as np
import pytest
from src.orbit import solar_draws
from src.records import read_json

model=import_module("experiments.0012-profile.run")


def test_fourth_harmonic_and_gradient():
    d=model.fourier_check(.02)
    for kind in ["smooth","exp"]:
        assert d[kind]==pytest.approx(d["leading_"+kind],rel=.005,abs=1e-12)
    cfg=read_json("configs/0008-galactic-orbits.json")
    draws=solar_draws(cfg).iloc[:2].copy()
    draws["L_pc"]=[200,400]
    draws["profile"]=["smooth","exp"]
    f=model.Profiles(cfg,draws)
    r=np.array([8.,9.])
    z=np.array([.05,-.07])
    h=1e-5
    a,b=f.gradient(r,z)
    np.testing.assert_allclose(a,(f.value(r+h,z)-f.value(r-h,z))/(2*h),rtol=1e-7)
    np.testing.assert_allclose(b,(f.value(r,z+h)-f.value(r,z-h))/(2*h),rtol=1e-7)
