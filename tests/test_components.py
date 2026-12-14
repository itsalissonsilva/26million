"""Controlled phase, sign, mass normalization and independent interpolation checks."""
import numpy as np
import pytest
from scipy.integrate import quad
from scipy.interpolate import RectBivariateSpline
from src.mcmillan import Grid, disks, vertical
from src.orbit import C
from src.records import read_json
from src.tidal_components import Interpolator, phasors, interference

CFG = read_json("configs/0013-components.json")


def test_interference_and_time_origin():
    t = np.arange(1001)
    phase = .6
    omega = 2*np.pi/20
    wave = np.cos(omega*t+phase)
    a, b, d = 3+wave, 4-.5*wave, 2+.2*np.cos(omega*t+phase+np.pi/2)
    y = np.column_stack([a+b+d, a, b, d])
    z, mean = phasors(t, y, .05)
    np.testing.assert_allclose(z[0, 1:]*mean[0], np.exp(1j*phase)*np.array([1., -.5, .2j]), atol=1e-12)
    s = interference(z[0])
    assert s["shares"][1] < 0 and s["pairs"][0, 1] < 0
    assert abs(s["pairs"][0, 2]) < 1e-14
    assert s["closure"] < 1e-12 and s["power_error"] < 1e-12
    shifted = phasors(t+5, y, .05)[0]
    np.testing.assert_allclose(shifted, -1j*z, atol=1e-13)


def test_constant_null_and_missing():
    t = np.arange(1001)
    y = np.ones((len(t), 2))
    z = phasors(t, y, .05)[0]
    assert np.max(abs(z)) < 1e-14
    with pytest.raises(ValueError):
        interference(z[0])
    y[123, 1] = np.nan
    with pytest.raises(ValueError):
        phasors(t, y, .05)


def test_density_normalization_and_matching():
    model = CFG["reference"]
    for p in CFG["profiles"]:
        for i, (_, _, d, _, law) in enumerate(disks(model, p)):
            def h(z):
                return vertical(z, d, law)[0]
            assert 2*quad(h, 0, np.inf)[0] == pytest.approx(1.)
            assert h(0.) == pytest.approx(.5/d)
            if i < 2 and p in ("native", "stars_rms"):
                m2 = 2*quad(lambda z: z*z*h(z), 0, np.inf)[0]
                assert m2 == pytest.approx(2*[.3, .9][i]**2)
            z = .07
            e = 1e-5
            dd = (vertical(z+e, d, law)[2]-vertical(z-e, d, law)[2])/(2*e)
            assert dd == pytest.approx(h(z), rel=1e-7)


def test_reconstructed_galpy_grid_and_curvatures():
    grid = Grid(CFG)
    interp = Interpolator(grid)
    fields, _ = grid.fields(CFG["reference"])
    coeff = interp.coefficients(fields)
    with np.load("data/processed/galactic/McMillan17.npz") as data:
        np.testing.assert_allclose(fields.sum(0), data["phi"], rtol=0., atol=1e-6)
    for R, z in [(7.22, -.022), (8.3, .0), (8.97, .072), (9.3, .122)]:
        val, gr, gz, k = interp.probe(R, z, coeff)
        for j, phi in enumerate(fields):
            s = RectBivariateSpline(grid.rs, grid.zs, phi, kx=5, ky=5)
            assert k[j+1] == pytest.approx(C**2*s.ev(R, abs(z), dy=2), abs=3e-11)
        assert k[0] == pytest.approx(k[1:].sum(), abs=1e-12)
        assert np.sign(z) == np.sign(gz) and gr > 0 and val < 0
    with pytest.raises(ValueError):
        interp.probe(8., .43, coeff)
