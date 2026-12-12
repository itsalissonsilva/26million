from importlib import import_module

import numpy as np
import pytest

cal = import_module("experiments.0004-calibration.run")


def test_shared_shift_preserves_order_and_endpoints():
    times = np.array([0, 10, 25, 50, 100])
    shifted = cal.shared_warp(times, 0, 100, 2)
    assert np.all(np.diff(shifted) > 0)
    np.testing.assert_allclose(shifted[[0, 3, 4]], [0, 52, 100])
    with pytest.raises(ValueError):
        cal.shared_warp(times, 0, 100, -40)


def test_selection_and_search():
    selected = cal.peaks(np.array([[3., 2, 3, 2, 4], [1., 2, 2, 1, 0]]))
    assert selected.tolist() == [[True, False, True, False, True], [False] * 5]
    ages = (4 + np.arange(10) * 26)[None, :]
    top, winner = cal.scan(ages, np.array([23, 26, 30]), 5)
    assert top[0] == pytest.approx(1)
    assert winner[0] == 26
