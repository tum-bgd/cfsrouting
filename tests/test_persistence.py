"""Persistent alternatives on continuous cost rasters (cfsrouting.persistence)."""
import numpy as np
import pytest

import cfsrouting as cfs
from cfsrouting.persistence import persistent_alternatives, route_height, separation


def hill_cost(noise=0.0, seed=0):
    """Slope cost of a DEM with a 300 m hill between two valleys, nothing blocked."""
    r, c = np.mgrid[0:120, 0:160].astype(float)
    z = 300 * np.exp(-((r - 60) ** 2 + (c - 80) ** 2) / (2 * 18 ** 2)) + 0.5 * r
    z += np.random.default_rng(seed).normal(0, noise, z.shape)
    gy, gx = np.gradient(z)
    return 1 + 2 * np.hypot(gx, gy) ** 2


def side(path):
    return int(np.sign(np.mean(path[:, 0] - 60)))


def test_homotopy_alone_finds_one_class_on_a_dem():
    """The motivating failure: no blocked cell, so plain homotopy merges everything."""
    cost = hill_cost()
    assert cfs.mask_from_cost(cost).sum() == 0
    res = cfs.penalty_alternatives(cfs.Grid.from_cost(cost), cfs.mask_from_cost(cost),
                                   (60, 5), (60, 154), max_iter=100, patience=None)
    assert len(res.alternatives) == 1


def test_smooth_dem_gives_one_route_per_side_of_the_hill():
    cost = hill_cost()
    res = persistent_alternatives(cost, (60, 5), (60, 154), max_iter=100)
    assert len(res.alternatives) == 2
    a, b = res.alternatives
    assert a.persistence == np.inf and b.persistence > 100
    assert {side(a.path), side(b.path)} == {-1, 1}
    assert b.elder == 0 and b.death == pytest.approx(max(a.height, b.height))
    assert b.birth == pytest.approx(res.separation[0, 1])


def test_noisy_dem_persistence_gap_separates_the_hill_from_noise():
    cost = hill_cost(noise=1.5)
    res = persistent_alternatives(cost, (60, 5), (60, 154), max_iter=100, return_diagram=True)
    pers = np.sort(res.diagram[:, 2] - res.diagram[:, 1])[::-1]
    assert pers[0] > 4 * pers[1]                      # one far point, the rest near the diagonal
    res = persistent_alternatives(cost, (60, 5), (60, 154), max_iter=100, min_persistence=100)
    assert len(res.alternatives) == 2
    assert {side(a.path) for a in res.alternatives} == {-1, 1}


def test_binary_obstacle_reduces_to_homotopy():
    cost = np.ones((21, 30))
    cost[8:13, 12:18] = np.inf
    res = persistent_alternatives(cost, (10, 2), (10, 28), max_iter=60)
    assert len(res.alternatives) == 2
    assert all(a.persistence == np.inf for a in res.alternatives)
    assert res.separation[0, 1] == np.inf


def test_separation_and_height():
    cost = np.ones((7, 9))
    cost[3, 4] = 5.0                                  # a bump between the two routes
    cost[0, 4] = 2.0                                  # the upper route crosses a small rise
    upper = np.array([(3, 0)] + [(2, 1), (1, 2), (0, 3), (0, 4), (0, 5), (1, 6), (2, 7)] + [(3, 8)])
    lower = upper.copy()
    lower[:, 0] = 6 - lower[:, 0]
    assert route_height(cost, upper) == 2.0 and route_height(cost, lower) == 1.0
    assert separation(cost, upper, lower) == 5.0       # persistence 5 - 2 = 3
    assert separation(cost, upper, upper) == 2.0       # no enclosed region: M = max(h)
    with pytest.raises(ValueError):
        separation(cost, upper, lower[:-1])


def test_levels_and_limits():
    cost = hill_cost()
    res = persistent_alternatives(cost, (60, 5), (60, 154), max_iter=30, levels=[5.0, 50.0],
                                  max_alternatives=1)
    assert len(res.alternatives) == 1 and res.separation.shape == (1, 1)
    res = persistent_alternatives(cost, (60, 5), (60, 154), max_iter=100, max_stretch=1.01)
    assert len(res.alternatives) == 1
