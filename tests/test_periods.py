import numpy as np
import pytest

from src.periods import (best_hits, circular, exposure, least_squares, monte_carlo,
                         residuals, uniform_events)
from src.records import events


def test_phase_sign_and_periodic_train():
    ages = 9.5 + np.arange(10) * 27.16
    r, phase = circular(ages, [27.16])
    np.testing.assert_allclose(r, 1)
    np.testing.assert_allclose(phase, 9.5)
    np.testing.assert_allclose(least_squares(ages, 27.16), [9.5, 0], atol=1e-10)
    np.testing.assert_allclose(residuals([25, 0, 2], 26, 1), [-2, -1, 1])


def test_no_resultant_and_missing_times():
    r, phase = circular([0, 5, 10, 15], [20])
    assert r[0] < 1e-12 and np.isnan(phase[0])
    with pytest.raises(ValueError):
        least_squares([0, np.nan], 26)


def test_independent_dense_phase_grid():
    rng = np.random.default_rng(8)
    for ages in rng.uniform(0, 250, (8, 12)):
        phi, sd = least_squares(ages, 26)
        brute = residuals(ages, 26, np.arange(0, 26, 0.002)[:, None])
        assert np.isclose(np.sqrt((brute**2).sum(axis=1).min()/11), sd, atol=1e-6)
        assert abs(residuals(ages, 26, phi).mean()) < 1e-10
        r, _ = circular(ages, [26])
        cos_sum = sum(np.cos(2 * np.pi * ages / 26))
        sin_sum = sum(np.sin(2 * np.pi * ages / 26))
        assert np.isclose(r[0], np.hypot(cos_sum, sin_sum) / len(ages))


def test_finite_exposure_and_best_arc():
    times = np.linspace(0, 470, 200001)
    q = exposure((0, 470), 27.16, 9.5, 3)
    assert abs(np.mean(abs(residuals(times, 27.16, 9.5)) <= 3) - q) < 2e-5
    assert best_hits([24, 0, 4, 12], [26], 3)[0] == 3
    assert exposure((0, 26), 26, 0, 3) == pytest.approx(6 / 26)


def test_null_generation_and_ties():
    samples = uniform_events(np.random.default_rng(4), 12, [11.3, 253], 100, 6.2)
    assert np.diff(samples, axis=1).min() >= 6.2
    assert samples.min() >= 11.3 and samples.max() <= 253
    assert monte_carlo([1, 2, 3], 3)["p_plus_one"] == 0.5
    assert monte_carlo([1, 2, 3], 4)["p_plus_one"] == 0.25


def test_verified_event_inputs():
    rs = events("data/processed/rs1984-events.csv")
    mb = events("data/processed/mb2014-events.csv")
    assert len(rs) == 12 and len(mb) == 25
    assert (mb.event_group == "cambrian").sum() == 6
    assert (mb.event_group == "big_five").sum() == 6
