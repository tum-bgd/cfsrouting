"""Tests for the normalised bottleneck map (cfsrouting.bottleneck)."""
import numpy as np
import pytest

import cfsrouting as cfs
from cfsrouting import Grid


def two_rooms():
    """Two rooms joined by a one-cell door at (20, 40), with an obstacle in each room."""
    m = np.zeros((41, 81), np.uint8)
    m[:, 40] = 1
    m[20, 40] = 0
    m[14:27, 15:26] = 1
    m[14:27, 55:66] = 1
    return m


CROSSING = [((20, 3), (20, 77)), ((5, 5), (35, 75)), ((35, 8), (6, 70)), ((10, 30), (30, 50))]


def test_scores_are_fractions():
    m = two_rooms()
    res = cfs.homotopy_bottleneck(Grid.from_mask(m), m, n_pairs=10, k=3, seed=0)
    for raster in (res.score, res.baseline):
        assert raster.shape == m.shape
        assert raster.min() >= 0 and raster.max() <= 1
        assert np.all(raster[m == 1] == 0)
    assert len(res.pairs) == 10 and len(res.routes_per_pair) == 10
    assert all(1 <= kp <= 3 for kp in res.routes_per_pair)
    np.testing.assert_allclose(res.excess, res.score - res.baseline)


def test_door_is_unavoidable_and_open_space_is_not():
    m = two_rooms()
    res = cfs.homotopy_bottleneck(Grid.from_mask(m), m, pairs=CROSSING, k=4, radius=2)
    assert max(res.routes_per_pair) > 1  # alternatives exist around the obstacles
    # every route of every crossing pair passes the door: score == baseline == 1
    assert res.score[20, 40] == pytest.approx(1.0)
    assert res.baseline[20, 40] == pytest.approx(1.0)
    assert res.ratio[20, 40] == pytest.approx(1.0)
    # cells used by shortest paths in open space are avoided by some alternatives
    open_cells = (res.baseline > 0) & (m == 0)
    open_cells[20, 40] = False
    assert np.nanmin(res.ratio[open_cells]) < 1.0


def test_endpoints_are_excluded():
    m = np.zeros((30, 50), np.uint8)
    s, t = (15, 3), (15, 46)
    res = cfs.homotopy_bottleneck(Grid.from_mask(m), m, pairs=[(s, t)], k=2, radius=4)
    rr, cc = np.ogrid[:30, :50]
    near = ((rr - s[0]) ** 2 + (cc - s[1]) ** 2 <= 16) | ((rr - t[0]) ** 2 + (cc - t[1]) ** 2 <= 16)
    assert np.all(res.score[near] == 0) and np.all(res.baseline[near] == 0)
    assert res.baseline[~near].max() == pytest.approx(1.0)


def test_k1_equals_null_model():
    m = two_rooms()
    res = cfs.homotopy_bottleneck(Grid.from_mask(m), m, n_pairs=8, k=1, seed=3)
    np.testing.assert_allclose(res.score, res.baseline)
    assert np.all(res.excess == 0)


def test_seed_reproducible():
    m = two_rooms()
    g = Grid.from_mask(m)
    a = cfs.homotopy_bottleneck(g, m, n_pairs=6, k=2, seed=7)
    b = cfs.homotopy_bottleneck(g, m, n_pairs=6, k=2, seed=7)
    c = cfs.homotopy_bottleneck(g, m, n_pairs=6, k=2, seed=8)
    assert a.pairs == b.pairs and np.array_equal(a.score, b.score)
    assert a.pairs != c.pairs


def test_sample_pairs_respects_distance_and_connectivity():
    m = np.zeros((20, 40), np.uint8)
    m[:, 20] = 1  # two disconnected halves
    g = Grid.from_mask(m)
    pairs = cfs.sample_pairs(g, 15, min_distance=5, rng=np.random.default_rng(0))
    for s, t in pairs:
        assert np.hypot(s[0] - t[0], s[1] - t[1]) >= 5
        assert (s[1] < 20) == (t[1] < 20)  # same half, i.e. connected


def test_min_baseline_and_errors():
    m = two_rooms()
    g = Grid.from_mask(m)
    res = cfs.homotopy_bottleneck(g, m, n_pairs=5, k=2, seed=1, min_baseline=0.5)
    assert np.all(np.isnan(res.ratio[res.baseline <= 0.5]))
    with pytest.raises(ValueError):
        cfs.homotopy_bottleneck(g, m, k=0)
    with pytest.raises(ValueError):
        cfs.homotopy_bottleneck(g, m[:, :-1])
    with pytest.raises(ValueError):
        cfs.sample_pairs(Grid.from_mask(np.ones((5, 5), np.uint8)), 3)


def test_bottleneck_map_exclude_radius():
    g = Grid.from_mask(np.zeros((20, 30), np.uint8))
    usage = cfs.bottleneck_map(g, (10, 2), (10, 27), iterations=10, exclude_radius=2)
    assert np.isnan(usage[10, 2]) and np.isnan(usage[10, 27]) and not np.isnan(usage[10, 15])
