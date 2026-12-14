from importlib import import_module

import numpy as np
from scipy.integrate import quad

from src.mcmillan import vertical
from src.records import read_json
from src.vertical_refit import (density_integral, halo_phi, halo_v2, propose,
                                quantiles, sphere, stratify, weights)


def test_moments_and_sphere():
    for law in ("exp", "sech", "core", "gauss"):
        def h(z):
            return density_integral(z, .26, law, .2)
        z0 = .021
        profile = h(np.arange(0., 2, .01))
        assert min(profile) >= 0. and np.all(np.diff(profile) <= 0.)
        assert h(0.) > 0.
        assert np.isclose(2*quad(h, 0, np.inf)[0], 1.)
        assert np.isclose(2*quad(lambda z: z*z*h(z), 0, np.inf)[0], 2*.26**2)
        avg = quad(lambda x: .75*(1-x*x)*h(z0+.1*x), -1, 1, points=[-10*z0])[0]
        assert np.isclose(avg, sphere(.26, law, .2, z0), rtol=1e-10)
        assert np.isclose(quad(h, 0, 1)[0], density_integral(1., .26, law, .2, 2))
    assert abs(density_integral(1.e-6, .26, "core", .2) -
               density_integral(0., .26, "core", .2)) < 1.e-9
    assert np.isclose(density_integral(.105, .105/2, "gauss", .2),
                      np.exp(-1)/(.105*np.sqrt(np.pi)))
    assert np.isclose(vertical(.1, .26, "exp")[0], density_integral(.1, .26, "exp", .2))


def test_halo_speeds():
    R, a, G = 8.275, 20., 4.302e-6
    slope = (halo_phi(R+.0001, a, G)-halo_phi(R-.0001, a, G))/.0002
    assert np.isclose(R*slope, halo_v2(R, a, G), rtol=1.e-8)


def test_proposals_and_no_spiral_leakage():
    cfg = read_json("configs/0014-refit.json")
    p = propose(cfg, read_json(cfg["base"]), cfg["seed"], 6)
    assert np.allclose(p["cold"]+p["warm1"]+p["warm2"], p["atomic"])
    assert np.allclose(p["thin"]+p["thick"], p["stars"])
    ones = np.ones_like(p["stars"])
    p.update(phi400=300*ones, rho100=.04*ones, slope=-1.7*ones, rho_dm=.012*ones)
    a, b = (weights(k, p, cfg) for k in ("exp", "exp_free"))
    p["phi400"] += 200.
    assert np.array_equal(b, weights("exp_free", p, cfg))
    assert weights("exp", p, cfg).sum() < a.sum()*1e-10
    p["rho_dm"][0] = -.01
    assert weights("exp", p, cfg)[0] == 0


def test_stratified_resampling():
    w = np.array([0., 1., 0., 3.])
    idx = stratify(w, 100, 123)
    assert np.array_equal(idx, stratify(w, 100, 123))
    assert np.array_equal(np.bincount(idx), [0, 25, 0, 75])
    assert np.all(quantiles(np.array([99., 4., 7., 4.]), w) == 4.)


def test_resolution_flags_other_lines():
    separation = import_module("experiments.0014-refit.audit").separation
    # 4 fz - fR equals 2 fz + 3 fR at fz = 2 fR.
    bins = separation(np.array([.012, .011]), np.array([.006, .006]), 4000)
    assert bins[0] < 1e-10 and bins[1] > 2
