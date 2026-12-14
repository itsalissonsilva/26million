import numpy as np
import pytest

from src.mcmillan import Grid
from src.moving_galaxy import C, force, integrate, orientation, parameters, scenario
from src.phase_coherence import circular, clock, contrast, operator, phase, project, wrap
from src.records import read_json
from src.tidal_components import Interpolator, evolve
from src.tides import Bar

CFG = read_json("configs/0015-coherence.json")


@pytest.fixture(scope="module")
def model():
    base = read_json("configs/0013-components.json")
    g = Grid(base)
    it = Interpolator(g)
    field = it.coefficients(g.fields(base["reference"])[0])
    return field, it.radial, it.height


def test_tilt_and_bar_derivatives(model):
    field, r, h = model
    par = parameters(CFG)
    for name in ("both", "fading", "jacobi"):
        m = scenario(CFG, par, name, 8.23, 234.)
        t = 182.
        inc, di, phi = orientation(t, m)
        assert inc <= 0 and phi < 0
        assert np.isclose(di, (orientation(t+.01, m)[0]-orientation(t-.01, m)[0])/.02)
        Q = np.array([[1., 0, 0], [0, np.cos(inc), -np.sin(inc)], [0, np.sin(inc), np.cos(inc)]])
        p = Q @ np.array([8.1, -2., -.073])
        def read(a, vec=m):
            H = np.empty((3, 3))
            data = force(*a, t, vec, field[0], r, h, np.empty((6, 6)), H, True)
            return np.array(data[:3]), data[3], -C**2*Q@H@Q.T
        acc, _, tensor = read(p)
        eps = 2.e-5
        grad = []
        for v in eps*np.eye(3):
            plus, minus = read(p+v), read(p-v)
            grad.append((plus[1]-minus[1])/(2*eps))
        np.testing.assert_allclose(acc, -C**2*np.array(grad), atol=3.e-11)
        jac = np.array([(read(p+v)[0]-read(p-v)[0])/(2*eps) for v in eps*np.eye(3)])
        np.testing.assert_allclose(tensor, jac, atol=2.e-10)
        no_bar = m.copy()
        no_bar[0] = 0.
        assert abs(np.trace(tensor-read(p, no_bar)[2])) < 1.e-14
        if name == "jacobi":
            old = Bar(dict(speed=par["speed"], angle_deg=par["angle_deg"],
                           epsilon=2*.01/3, vc=234., R0=8.23))
            np.testing.assert_allclose(acc-read(p, no_bar)[0], old(p, t), atol=1.e-14)
            np.testing.assert_allclose(tensor-read(p, no_bar)[2], old.tensor(p, t), atol=1.e-14)


def test_static_reproduction_and_jacobi(model):
    field, r, h = model
    ic = np.array([8.23, .0208, 10.5, 250.1097, 7.3])
    for name in ("static", "jacobi"):
        m = scenario(CFG, parameters(CFG), name, 8.23, 234.)
        data, trail = integrate(ic, field[0], r, h, m, .25, 200, 500)
        assert np.allclose(data[200, :3], [8.23, 0., .0208])
        if name == "static":
            _, tide, _, _ = evolve(ic, field, r, h, 2000, .25, 4)
            np.testing.assert_allclose(data[200:701, 6], tide[:, 0], atol=2.e-11)
            np.testing.assert_allclose(data[:, 6], data[:, 7])
        else:
            E = data[:, 14]+m[2]/C*data[:, 15]
            assert np.max(abs(E-E[200]))/234**2 < 1.e-5


def test_synthetic_leakage_and_direction():
    fz, fr = .011, .0063
    t = np.arange(-200, 701)
    coeff, cond = operator(fz, fr, 250, CFG["nuisance_z_R"])
    f = 4*fz-fr
    c = np.array([0, 250, 500])
    background = 1+.4*np.cos(2*np.pi*fr*t)+.15*np.sin(4*np.pi*fz*t)
    assert np.max(abs(project(background, 200, c, f, coeff))) < 1.e-10
    signal = background+.003*np.cos(2*np.pi*(f*t+.17))
    z = project(signal, 200, c, f, coeff)
    np.testing.assert_allclose(phase(z), .17, atol=1.e-10)
    mixed, nz, nr = clock(t, np.array([np.sin(2*np.pi*fz*t), np.sin(2*np.pi*fr*t)]).T, c)
    np.testing.assert_allclose(mixed, c*f, atol=2.e-5)
    assert wrap(-.6) == .4
    R, mu, p = circular(np.array([[.125, .25], [.125, -.25]]), np.ones((2, 1)), .125)
    np.testing.assert_allclose(R, [1., 0.], atol=1.e-12)
    np.testing.assert_allclose(p, [1., 0.])


def test_detuning_and_changed_phase_are_distinct():
    lags = np.arange(0, 501, 25)
    fz, fr = .011, .006
    mix = 4*fz-fr
    def history(shift):
        z = np.exp(2j*np.pi*(shift+.13))
        return dict(c=z, wide=z, normal=z, clock=mix*lags+shift, nr=lags*0, nz=lags*0)
    control = history(0.*lags)
    shift = .0007*lags
    d = contrast(history(shift), control, dict(fz=fz, fR=fr, phase_rad=.13*2*np.pi,
                                                amp_pct=1.), CFG, mix+.001)
    np.testing.assert_allclose(d["paired"], shift, atol=1.e-12)
    np.testing.assert_allclose(d["fixed"], shift-.001*lags, atol=1.e-12)
    np.testing.assert_allclose(d["clock_fixed"], d["fixed"], atol=1.e-12)
    np.testing.assert_allclose(d["clock"], d["paired"], atol=1.e-12)
    np.testing.assert_allclose(d["static_error"], 0., atol=1.e-12)


def test_missing_phase_is_not_retained():
    d = np.array([[0., np.nan], [0., .01]])
    R, _, frac = circular(d, np.array([[.7], [.3]]), .125)
    np.testing.assert_allclose(R, 1.)
    np.testing.assert_allclose(frac, [1., .3])
