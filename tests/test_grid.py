"""Tests for the Grid class (implicit grid graph, cost rasters, A*, penalties)."""
import heapq
import math

import numpy as np
import pytest

import cfsrouting as cfs
from cfsrouting import Grid


def reference_dist(cost, start, neighbourhood=8, corner_cutting=False, mult=None):
    """Plain-Python Dijkstra used as ground truth."""
    rows, cols = cost.shape
    ok = lambda r, c: 0 <= r < rows and 0 <= c < cols and np.isfinite(cost[r, c]) and cost[r, c] > 0
    dirs = [(-1, 0), (1, 0), (0, -1), (0, 1), (-1, -1), (-1, 1), (1, -1), (1, 1)][:neighbourhood]
    dist = np.full(cost.shape, np.inf)
    dist[start] = 0
    pq = [(0.0, start)]
    while pq:
        d, (r, c) = heapq.heappop(pq)
        if d > dist[r, c]:
            continue
        for k, (dr, dc) in enumerate(dirs):
            nr, nc = r + dr, c + dc
            if not ok(nr, nc) or not ok(r, c):
                continue
            if dr and dc and not corner_cutting and not (ok(nr, c) and ok(r, nc)):
                continue
            w = (math.sqrt(2) if dr and dc else 1.0) * (cost[r, c] + cost[nr, nc]) / 2
            nd = d + w
            if nd < dist[nr, nc]:
                dist[nr, nc] = nd
                heapq.heappush(pq, (nd, (nr, nc)))
    return dist


def random_cost(rng, shape, blocked=0.25):
    cost = rng.uniform(0.5, 3.0, size=shape)
    cost[rng.random(shape) < blocked] = np.inf
    cost[0, 0] = 1.0
    return cost


@pytest.mark.parametrize("neighbourhood", [4, 8])
@pytest.mark.parametrize("corner_cutting", [False, True])
@pytest.mark.parametrize("seed", range(4))
def test_tree_matches_reference(neighbourhood, corner_cutting, seed):
    rng = np.random.default_rng(seed)
    cost = random_cost(rng, (13, 21))
    g = Grid.from_cost(cost, neighbourhood=neighbourhood, corner_cutting=corner_cutting)
    dist = g.shortest_path_tree((0, 0))
    ref = reference_dist(cost, (0, 0), neighbourhood, corner_cutting)
    np.testing.assert_allclose(dist, ref)


@pytest.mark.parametrize("seed", range(6))
def test_astar_equals_dijkstra(seed):
    rng = np.random.default_rng(seed)
    cost = random_cost(rng, (30, 17))
    g = Grid.from_cost(cost)
    dist = g.shortest_path_tree((0, 0))
    for _ in range(10):
        t = (int(rng.integers(30)), int(rng.integers(17)))
        pa = g.shortest_path((0, 0), t, astar=True)
        pd = g.shortest_path((0, 0), t, astar=False)
        if np.isinf(dist[t]):
            assert pa.shape == (0, 2) and pd.shape == (0, 2)
        else:
            assert g.path_cost(pa) == pytest.approx(dist[t])
            assert g.path_cost(pd) == pytest.approx(dist[t])
            assert g.path_cost(g.path_to(t)) == pytest.approx(dist[t])


def test_astar_stays_optimal_with_discounting_penalty():
    rng = np.random.default_rng(1)
    cost = random_cost(rng, (25, 25), blocked=0.1)
    g = Grid.from_cost(cost)
    p = g.shortest_path((0, 0), (24, 24))
    g.penalise(p, 0.3)  # factor < 1 must keep the heuristic admissible
    a = g.shortest_path((0, 0), (24, 24), astar=True)
    d = g.shortest_path((0, 0), (24, 24), astar=False)
    assert g.path_cost(a) == pytest.approx(g.path_cost(d))


def test_cost_raster_routes_around_expensive_area():
    cost = np.ones((21, 21))
    cost[:18, 10] = 50.0  # expensive wall with a cheap gap at the bottom
    g = Grid.from_cost(cost)
    p = g.shortest_path((0, 0), (0, 20))
    assert all(cost[r, c] == 1.0 for r, c in p)


def test_four_neighbourhood_uses_orthogonal_steps():
    g = Grid.from_mask(np.zeros((6, 9), np.uint8), neighbourhood=4)
    p = g.shortest_path((0, 0), (5, 8))
    steps = np.abs(np.diff(p, axis=0)).sum(axis=1)
    assert np.all(steps == 1) and len(p) == 5 + 8 + 1


def test_penalise_and_reset():
    g = Grid.from_mask(np.zeros((10, 10), np.uint8))
    p = g.shortest_path((0, 0), (0, 9))
    base = g.path_cost(p)
    g.penalise(p, 3.0)
    assert g.path_cost(p) == pytest.approx(3 * base)
    q = g.shortest_path((0, 0), (0, 9))
    assert g.path_cost(q) < 3 * base and not np.array_equal(p, q)
    g.reset_weights()
    assert g.path_cost(p) == pytest.approx(base)


def test_symmetric_penalty():
    g = Grid.from_mask(np.zeros((5, 5), np.uint8))
    p = g.shortest_path((0, 0), (0, 4))
    g.penalise(p, 2.0, symmetric=True)
    assert g.path_cost(p[::-1]) == pytest.approx(2 * 4)


def test_mean_weights_matches_legacy_getweights():
    m = np.zeros((12, 7), np.uint8)
    m[4:7, 2:5] = 1
    h = cfs.graphFromBitmap(m, 0)
    cfs.dijkstra(h, [0, 0])
    path = cfs.getpath(h, [11, 6], 2.0).reshape(-1, 2)
    legacy = np.zeros(m.shape)
    cfs.getweights(h, legacy)

    g = Grid.from_mask(m)
    g.penalise(path, 2.0)
    np.testing.assert_allclose(g.mean_weights(), legacy)
    cfs.freeGraph(h)
    with pytest.raises(IndexError):
        cfs.dijkstra(h, [0, 0])


def test_unreachable_and_blocked():
    m = np.zeros((5, 5), np.uint8)
    m[:, 2] = 1
    g = Grid.from_mask(m)
    assert g.shortest_path((0, 0), (0, 4)).shape == (0, 2)
    assert g.shortest_path((0, 2), (0, 0)).shape == (0, 2)  # start blocked
    assert not g.passable((0, 2)) and g.passable((0, 0))
    assert g.shortest_path((1, 1), (1, 1)).tolist() == [[1, 1]]


def test_errors():
    g = Grid.from_mask(np.zeros((3, 4), np.uint8))
    assert g.shape == (3, 4)
    with pytest.raises(IndexError):
        g.shortest_path((0, 0), (3, 0))
    with pytest.raises(RuntimeError):
        g.path_to((1, 1))
    with pytest.raises(ValueError):
        Grid.from_mask(np.zeros((3, 4), np.uint8), neighbourhood=6)
    with pytest.raises(ValueError):
        Grid.from_cost(np.ones((2, 3)), neighbourhood=6)
    assert math.isinf(g.path_cost([[0, 0], [2, 2]]))
