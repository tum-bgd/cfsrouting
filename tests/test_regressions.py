"""Regression tests for cfsrouting. Run with: python -m pytest tests"""
import numpy as np
import pytest

import cfsrouting as cfs


def pt(r, c):
    return np.array([r, c], dtype=np.uint32)


def route(m, s, t, penalty=1.0, **kw):
    h = cfs.graphFromBitmap(m, 0, **kw)
    cfs.dijkstra(h, pt(*s))
    return h, cfs.getpath(h, pt(*t), penalty).reshape(-1, 2)


def assert_valid_path(m, path, s, t):
    assert tuple(path[0]) == s and tuple(path[-1]) == t
    assert np.all(m[path[:, 0], path[:, 1]] == 0), "path enters an obstacle"
    steps = np.abs(np.diff(path.astype(int), axis=0))
    assert np.all(steps.max(axis=1) == 1), "path makes a non-neighbour jump"


@pytest.mark.parametrize("shape", [(5, 20), (20, 5), (7, 13), (1, 10), (10, 1)])
def test_non_square_rasters(shape):
    rows, cols = shape
    m = np.zeros(shape, np.uint8)
    s, t = (0, 0), (rows - 1, cols - 1)
    _, p = route(m, s, t)
    assert_valid_path(m, p, s, t)
    assert len(p) == max(rows, cols)  # octile optimum in an empty map


def test_wide_map_with_wall():
    m = np.zeros((5, 20), np.uint8)
    m[:4, 10] = 1  # wall with a gap in the bottom row
    _, p = route(m, (0, 0), (0, 19))
    assert_valid_path(m, p, (0, 0), (0, 19))
    assert (4, 10) in map(tuple, p)


def weights_after(penalty, symmetric=False):
    m = np.zeros((20, 20), np.uint8)
    h = cfs.graphFromBitmap(m, 0)
    cfs.dijkstra(h, pt(0, 0))
    cfs.getpath(h, pt(0, 19), penalty, symmetric)
    w = np.zeros(m.shape)
    cfs.getweights(h, w)
    return w


def test_penalty_value_is_used():
    base = weights_after(1.0)
    w11, w5 = weights_after(1.1), weights_after(5.0)
    assert not np.allclose(w11, w5)
    # the straight path along row 0 has unit edges; one edge per path cell
    # (except the last) is scaled by the penalty
    row = slice(0, 19)  # cells on the path that own a penalised out-edge
    assert np.all(w5[0, row] > w11[0, row])
    assert np.all(w11[0, row] > base[0, row])
    assert np.allclose(w5[1:], base[1:])  # nothing off the path changes


def test_symmetric_penalty_penalises_both_directions():
    one = weights_after(5.0, symmetric=False)
    both = weights_after(5.0, symmetric=True)
    # the end cell has no penalised out-edge one-way, but does symmetrically
    assert both[0, 19] > one[0, 19]


def test_no_corner_cutting_by_default():
    m = np.zeros((3, 3), np.uint8)
    m[0, 1] = 1
    m[1, 0] = 1
    _, p = route(m, (0, 0), (1, 1))
    assert len(p) == 0  # (0,0) is sealed off
    _, p = route(m, (0, 0), (1, 1), corner_cutting=True)
    assert p.tolist() == [[0, 0], [1, 1]]


def test_path_to_start_is_single_cell():
    m = np.zeros((4, 4), np.uint8)
    _, p = route(m, (2, 2), (2, 2))
    assert p.tolist() == [[2, 2]]


def test_invalid_handle_and_points():
    m = np.zeros((4, 6), np.uint8)
    h = cfs.graphFromBitmap(m, 0)
    with pytest.raises(IndexError):
        cfs.dijkstra(10**6, pt(0, 0))
    with pytest.raises(IndexError):
        cfs.dijkstra(h, pt(4, 0))
    with pytest.raises(IndexError):
        cfs.dijkstra(h, pt(0, 6))


def test_getpath_before_dijkstra_raises():
    h = cfs.graphFromBitmap(np.zeros((3, 3), np.uint8), 0)
    with pytest.raises(RuntimeError):
        cfs.getpath(h, pt(1, 1), 1.0)


def test_getweights_before_dijkstra_and_shape_check():
    m = np.zeros((3, 5), np.uint8)
    h = cfs.graphFromBitmap(m, 0)
    w = np.zeros(m.shape)
    cfs.getweights(h, w)
    assert w.min() >= 1.0
    with pytest.raises(ValueError):
        cfs.getweights(h, np.zeros((5, 3)))


@pytest.mark.parametrize("shape", [(10, 30), (30, 10)])
def test_fill_and_empty_on_non_square(shape):
    rows, cols = shape
    m = np.zeros(shape, np.uint8)
    poly = np.array([[1, 1], [1, cols - 2], [rows - 2, cols - 2], [rows - 2, 1]], dtype=np.double)
    cfs.fill(m, poly)
    assert m[rows // 2, cols // 2] == 1
    assert m[0, 0] == 0 and m[rows - 1, cols - 1] == 0

    obstacles = np.zeros(shape, np.uint8)
    assert cfs.empty(obstacles, poly, 0)
    obstacles[rows // 2, cols // 2] = 1
    assert not cfs.empty(obstacles, poly, 0)


def test_polygon_touching_border_does_not_crash():
    m = np.zeros((8, 12), np.uint8)
    poly = np.array([[0, 0], [0, 11], [7, 11], [7, 0], [3, 0]], dtype=np.double)  # vertex on a scanline
    cfs.fill(m, poly)
    assert m.sum() > 0
    assert cfs.empty(np.zeros((8, 12), np.uint8), poly, 0)


def test_homotopy_two_sides_of_obstacle():
    m = np.zeros((20, 30), np.uint8)
    m[8:12, 12:18] = 1
    above = np.array([[10, 2]] + [[5, c] for c in range(5, 26)] + [[10, 28]], dtype=np.double)
    below = np.array([[10, 2]] + [[15, c] for c in range(5, 26)] + [[10, 28]], dtype=np.double)
    above2 = above.copy(); above2[1:-1, 0] = 3
    assert not cfs.empty(m, np.vstack([above, np.flipud(below)]), 0)
    assert cfs.empty(m, np.vstack([above, np.flipud(above2)]), 0)
