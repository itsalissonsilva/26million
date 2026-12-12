import numpy as np
import pytest

from src.observation import brackets, pooled


def test_gaps_and_edges():
    x = np.array([[1, 0, 0, 1], [0, 1, 1, 1], [0, 1, 0, 1]], dtype=bool)
    masks = brackets(x)
    assert masks["interior"].sum(axis=0).tolist() == [0, 1, 3, 0]
    assert masks["adjacent"].sum(axis=0).tolist() == [0, 0, 2, 0]
    draws = np.array([[0, 1, 2], [0, 1, 2]])
    assert pooled(x, masks["interior"], draws)["lo"] == .25
    assert pooled(x, masks["adjacent"], draws)["fraction"] == .5
    with pytest.raises(ValueError):
        pooled(x, masks["adjacent"], np.array([[0, 0, 0]]))
