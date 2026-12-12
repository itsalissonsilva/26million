import numpy as np
import pytest
from src.galactic import G, K, radial_term, harmonic_gap, rho_for_gap, finite_gap, direct_gap, razor_gap


def test_density_units_and_sign():
    assert 4*np.pi*G*K*K == pytest.approx(.05653, rel=.001)
    assert harmonic_gap(.1, slope=0) == pytest.approx(41.8, abs=.1)
    assert harmonic_gap(.1, slope=-3) < harmonic_gap(.1, slope=0)
    assert harmonic_gap(rho_for_gap(26)) == pytest.approx(26)
    assert (.5e5)**1.5/1e6 == pytest.approx(11.18034)


def test_finite_orbit_integral():
    params = (.10, 200, radial_term())
    gap, amp, speed = finite_gap(20., 7., *params)
    assert amp > 20 and speed > 7 and gap > harmonic_gap(.1)
    assert direct_gap(20.,7.,*params) == pytest.approx(gap, abs=1e-5)
    assert finite_gap(1., .3, *params)[0] == pytest.approx(harmonic_gap(.1), rel=1e-4)
    assert razor_gap(speed, np.pi/K/harmonic_gap(.1), 0) == pytest.approx(harmonic_gap(.1))
