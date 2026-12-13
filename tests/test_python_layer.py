"""Tests for the Python layer: homotopy, alternatives, simplify, geo."""
import json

import numpy as np
import pytest

import cfsrouting as cfs
from cfsrouting import Grid, HomotopyLibrary, same_homotopy
from cfsrouting.simplify import _segment_free, bresenham, random_prune


def hall():
    """The three-obstacle hall from the notebooks, made non-square."""
    m = np.zeros((100, 130), np.uint8)
    m[30:50, 30:50] = 1
    m[55:60, 55:60] = 1
    m[70:90, 90:110] = 1
    return m


def free_walk(mask, cells):
    cells = np.asarray(cells)
    return np.all(mask[cells[:, 0], cells[:, 1]] == 0)


# ---- homotopy ----

def test_same_homotopy_and_library():
    m = np.zeros((21, 30), np.uint8)
    m[8:13, 12:18] = 1
    g = Grid.from_mask(m)
    above = g.shortest_path((10, 2), (10, 28))
    below = above.copy()
    below[:, 0] = 20 - below[:, 0]  # mirror below the obstacle (row 10 maps to itself)
    assert free_walk(m, below)
    assert not same_homotopy(m, above, below)
    assert same_homotopy(m, above, above)
    lib = HomotopyLibrary(m)
    assert lib.add(above) and lib.add(below) and not lib.add(above)
    assert len(lib) == 2 and lib.classify(below) == 1
    with pytest.raises(ValueError):
        same_homotopy(m, above, below[:-1])


def test_mask_from_cost():
    cost = np.array([[1.0, np.inf], [np.nan, 0.0]])
    assert cfs.mask_from_cost(cost).tolist() == [[0, 1], [1, 1]]


# ---- alternatives ----

def test_penalty_alternatives_on_hall():
    m = hall()
    g = Grid.from_mask(m)
    res = cfs.penalty_alternatives(g, m, (5, 5), (95, 125), factor=2.0, max_iter=400, patience=150)
    alts = res.alternatives
    assert len(alts) >= 4
    assert alts[0].stretch == pytest.approx(1.0)
    assert all(a.stretch >= 1.0 for a in alts)
    assert [a.cost for a in alts] == sorted(a.cost for a in alts)
    for i in range(len(alts)):
        assert free_walk(m, alts[i].path)
        for j in range(i):
            assert not same_homotopy(m, alts[i].path, alts[j].path)
    # penalties are reset afterwards
    p = g.shortest_path((5, 5), (95, 125))
    assert g.path_cost(p) == pytest.approx(alts[0].cost)
    assert res.usage.shape == m.shape


def test_alternatives_stopping_rules():
    m = hall()
    g = Grid.from_mask(m)
    res = cfs.penalty_alternatives(g, m, (5, 5), (95, 125), factor=2.0, max_classes=2)
    assert len(res.alternatives) == 2
    res = cfs.penalty_alternatives(g, m, (5, 5), (95, 125), factor=2.0, max_iter=400, max_stretch=1.05)
    assert all(a.stretch <= 1.05 for a in res.alternatives)
    with pytest.raises(ValueError):
        cfs.penalty_alternatives(g, m, (5, 5), (95, 125), factor=1.0)


def test_bottleneck_map_highlights_door():
    m = np.zeros((30, 40), np.uint8)
    m[:, 20] = 1
    m[14:16, 20] = 0  # door
    g = Grid.from_mask(m)
    usage = cfs.bottleneck_map(g, (15, 2), (15, 37), iterations=100)
    r, c = np.unravel_index(np.argmax(usage), usage.shape)
    assert abs(c - 20) <= 1 and 13 <= r <= 16


# ---- simplify ----

def test_path_length_and_bresenham():
    assert cfs.path_length([[0, 0], [3, 4], [3, 10]]) == pytest.approx(11.0)
    assert cfs.path_length(np.array([[5, 5], [0, 0]], dtype=np.uint32)) == pytest.approx(np.hypot(5, 5))
    line = list(bresenham((0, 0), (3, 5)))
    assert line[0] == (0, 0) and line[-1] == (3, 5)
    assert all(max(abs(a[0] - b[0]), abs(a[1] - b[1])) == 1 for a, b in zip(line, line[1:]))


def test_segment_cannot_squeeze_through_corner():
    m = np.zeros((4, 4), np.uint8)
    m[0, 1] = m[1, 0] = 1
    assert not _segment_free(m, (0, 0), (2, 2), 0)
    assert _segment_free(m, (2, 2), (3, 3), 0)


def test_string_pull_empty_map_is_straight():
    m = np.zeros((40, 60), np.uint8)
    p = Grid.from_mask(m).shortest_path((0, 0), (39, 59))
    s = cfs.string_pull(m, p)
    assert s.tolist() == [[0, 0], [39, 59]]


def test_string_pull_and_dp_keep_homotopy_and_avoid_obstacles():
    m = hall()
    g = Grid.from_mask(m)
    res = cfs.penalty_alternatives(g, m, (5, 5), (95, 125), factor=2.0, max_iter=200, max_classes=4)
    for alt in res.alternatives:
        for simplified in (cfs.string_pull(m, alt.path), cfs.douglas_peucker(alt.path, 3.0, mask=m)):
            assert np.array_equal(simplified[0], alt.path[0]) and np.array_equal(simplified[-1], alt.path[-1])
            assert cfs.path_length(simplified) <= cfs.path_length(alt.path) + 1e-9
            for a, b in zip(simplified, simplified[1:]):
                assert _segment_free(m, a, b, 0)
            assert same_homotopy(m, alt.path, simplified)


def test_douglas_peucker_without_mask():
    p = np.array([[0, 0], [1, 1], [2, 2], [3, 3], [3, 10]])
    assert cfs.douglas_peucker(p, 0.5).tolist() == [[0, 0], [3, 3], [3, 10]]


def test_random_prune_shortens_within_class():
    m = hall()
    g = Grid.from_mask(m)
    p = g.shortest_path((5, 5), (95, 125))
    g.penalise(p, 50.0)
    detour = g.shortest_path((5, 5), (95, 125))
    pruned = random_prune(m, detour, n_steps=800, rng=np.random.default_rng(0))
    assert cfs.path_length(pruned) <= cfs.path_length(detour)
    assert free_walk(m, pruned)
    assert same_homotopy(m, detour, pruned)


# ---- geo ----

def test_geogrid_coordinates_and_routing():
    from cfsrouting.geo import GeoGrid

    m = np.zeros((50, 80), np.uint8)
    m[10:40, 40] = 1
    # 10 m cells, north-up, origin (500000, 5300000)
    transform = (10.0, 0.0, 500000.0, 0.0, -10.0, 5300000.0)
    gg = GeoGrid.from_array(m, transform, walkable=0)
    xy = gg.to_world([[0, 0], [49, 79]])
    np.testing.assert_allclose(xy, [[500005.0, 5299995.0], [500795.0, 5299505.0]])
    np.testing.assert_array_equal(gg.to_cell(xy), [[0, 0], [49, 79]])
    path = gg.shortest_path((500005, 5299745), (500795, 5299745))
    assert path.shape[1] == 2 and len(path) > 2
    fc = gg.to_geojson([gg.to_cell(path)])
    json.dumps(fc)
    assert fc["features"][0]["geometry"]["type"] == "LineString"
    res = gg.alternatives((500005, 5299745), (500795, 5299745), factor=2.0, max_iter=200)
    assert len(res.alternatives) == 2  # above and below the wall


def test_geogrid_cost_mode():
    from cfsrouting.geo import GeoGrid

    slope = np.zeros((20, 30))
    slope[:, 15] = 45.0
    gg = GeoGrid.from_array(slope, (1, 0, 0, 0, -1, 20), cost_fn=lambda s: 1.0 + s / 5.0)
    assert gg.mask.sum() == 0
    assert len(gg.shortest_path((0.5, 10.5), (29.5, 10.5))) > 0


def test_geotiff_round_trip_and_rasterize(tmp_path):
    rasterio = pytest.importorskip("rasterio")
    shapely = pytest.importorskip("shapely")
    from rasterio.transform import from_origin
    from shapely.geometry import box

    from cfsrouting.geo import GeoGrid, rasterize

    transform = from_origin(0, 100, 1, 1)
    mask = rasterize([box(40, 20, 60, 80)], (100, 100), transform)
    assert mask.sum() == 20 * 60
    gg = GeoGrid.from_array(mask, transform, crs="EPSG:25832", walkable=0)
    out = tmp_path / "usage.tif"
    usage = cfs.bottleneck_map(gg.grid, (50, 5), (50, 95), iterations=20)
    gg.write_raster(out, usage)
    with rasterio.open(out) as ds:
        assert ds.crs.to_epsg() == 25832 and ds.transform == transform
        np.testing.assert_allclose(ds.read(1), usage.astype(np.float32))
    gg2 = GeoGrid.from_raster(out)  # cost mode from the written raster
    assert gg2.grid.shape == (100, 100)
    line = gg.to_linestring(gg.grid.shortest_path((50, 5), (50, 95)))
    assert not line.intersects(box(40.5, 20.5, 59.5, 79.5))


def test_alternatives_rejects_mismatched_mask():
    g = Grid.from_mask(np.zeros((10, 12), np.uint8))
    with pytest.raises(ValueError):
        cfs.penalty_alternatives(g, np.zeros((12, 10), np.uint8), (0, 0), (9, 11))
