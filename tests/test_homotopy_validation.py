"""Validation of the scanline homotopy test against exact winding numbers.

For two paths a, b with equal endpoints, the closed loop a + reverse(b) is
null-homologous in the plane minus the obstacles iff its winding number around
every obstacle is 0. The scanline test fills the loop with the even-odd rule,
so it decides whether every winding number is EVEN (homology mod 2). The two
agree whenever the loop is simple, which is the case for non-crossing paths.
"""
import numpy as np
import pytest

import cfsrouting as cfs


def winding_numbers(loop, points):
    a = loop[None, :, :] - points[:, None, :]
    b = np.roll(loop, -1, axis=0)[None, :, :] - points[:, None, :]
    cross = a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]
    dot = (a * b).sum(-1)
    return np.rint(np.arctan2(cross, dot).sum(1) / (2 * np.pi)).astype(int)


def random_map(rng, shape=(50, 70)):
    m = np.zeros(shape, np.uint8)
    for _ in range(rng.integers(2, 6)):
        r, c = rng.integers(4, shape[0] - 12), rng.integers(8, shape[1] - 12)
        m[r:r + rng.integers(2, 10), c:c + rng.integers(2, 10)] = 1
    m[:3, :3] = 0
    m[-3:, -3:] = 0
    return m


@pytest.mark.parametrize("seed", range(8))
def test_scanline_agrees_with_winding_numbers(seed):
    shapely = pytest.importorskip("shapely")
    from shapely.geometry import LinearRing

    rng = np.random.default_rng(seed)
    m = random_map(rng)
    g = cfs.Grid.from_mask(m)
    start, end = (1, 1), (m.shape[0] - 2, m.shape[1] - 2)
    paths = []
    for _ in range(15):
        p = g.shortest_path(start, end)
        paths.append(p)
        g.penalise(p, 1.3)
    obstacles = np.argwhere(m == 1).astype(float)
    checked = 0
    for i in range(len(paths)):
        for j in range(i):
            a, b = paths[i], paths[j]
            if np.array_equal(a, b):
                continue
            loop = np.vstack([a, b[::-1][1:-1]]).astype(float)
            if not LinearRing(loop).is_simple:
                continue
            exact = bool(np.all(winding_numbers(loop, obstacles) == 0))
            assert cfs.same_homotopy(m, a, b) == exact
            checked += 1
    assert checked > 0


def test_counterexample_even_winding_is_not_detected():
    """A loop winding twice around an obstacle is reported as 'empty' (homotopic)."""
    m = np.zeros((20, 20), np.uint8)
    m[9:11, 9:11] = 1
    square = np.array([[5, 5], [5, 15], [15, 15], [15, 5]], dtype=float)
    once = square
    twice = np.vstack([square, square])
    obstacle = np.array([[9.5, 9.5]])
    assert winding_numbers(once, obstacle)[0] != 0 and not cfs.empty(m, once, 0)
    assert abs(winding_numbers(twice, obstacle)[0]) == 2
    assert cfs.empty(m, twice, 0)  # the known limitation: parity only
