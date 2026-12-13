"""End-to-end smoke test of the legacy handle API (formerly tests/test.py)."""
import numpy as np

import cfsrouting as cfs


def test_legacy_pipeline():
    size = 25
    m = np.zeros((size, size), np.uint8)
    m[size // 2, size // 2] = 1
    handle = cfs.graphFromBitmap(m, 0)
    first = None
    for _ in range(3):
        cfs.dijkstra(handle, [10, 10])
        path = cfs.getpath(handle, [15, 15], 2).reshape(-1, 2)
        assert path[0].tolist() == [10, 10] and path[-1].tolist() == [15, 15]
        assert np.all(m[path[:, 0], path[:, 1]] == 0)
        if first is None:
            first = path
    poly = np.vstack([first, first[::-1]]).astype(float)
    assert cfs.empty(m, poly, 0)
    w = np.zeros(m.shape)
    cfs.getweights(handle, w)
    assert w.max() > np.sqrt(2)  # penalties raised some weights
    cfs.freeGraph(handle)
