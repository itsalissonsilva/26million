from importlib import import_module
import numpy as np
import pytest

comet=import_module("experiments.0010-comet-response.run")


def test_moment_normalization_and_delay():
    phase,weight=comet.kernel(.99,128)
    assert weight.sum()==pytest.approx(2.5*.99**2)
    assert np.average(phase,weights=weight)==pytest.approx(.5)
    assert comet.transfer(50000,35,np.inf,128)==pytest.approx(1)
    val=comet.transfer(50000,35,100000.,128)
    assert -np.angle(val)*100000/(2*np.pi)==pytest.approx(.5*50000**1.5/1e6)


def test_weak_tide_matches_first_order():
    check=comet.direct(10000,35,41.35,.1,26.5)
    assert check["relative_kick_error"] < .005
