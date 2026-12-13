"""Path simplification that preserves the homotopy class.

All functions take paths as (n, 2) arrays of (row, col) and a mask where
cells equal to ``walkable`` are free. A shortcut from vertex i to vertex j is
allowed only if the straight segment crosses no blocked cell and the region
between the segment and the original sub-path contains no blocked cell, so
the simplified path stays in the same homotopy class.
"""
from __future__ import annotations

from typing import Iterator, Optional, Tuple

import numpy as np

from ._core import empty


def path_length(path) -> float:
    """Euclidean length of a polyline (sum of segment lengths)."""
    p = np.asarray(path, dtype=np.float64).reshape(-1, 2)
    if len(p) < 2:
        return 0.0
    return float(np.sum(np.hypot(*np.diff(p, axis=0).T)))


def bresenham(p0, p1) -> Iterator[Tuple[int, int]]:
    """Cells on the Bresenham line from p0 to p1 (inclusive), as (row, col)."""
    r0, c0 = int(p0[0]), int(p0[1])
    r1, c1 = int(p1[0]), int(p1[1])
    dr, dc = abs(r1 - r0), abs(c1 - c0)
    sr = 1 if r1 >= r0 else -1
    sc = 1 if c1 >= c0 else -1
    err = dr - dc
    while True:
        yield r0, c0
        if r0 == r1 and c0 == c1:
            return
        e2 = 2 * err
        if e2 > -dc:
            err -= dc
            r0 += sr
        if e2 < dr:
            err += dr
            c0 += sc


def _segment_free(mask, p0, p1, walkable) -> bool:
    """Conservative check that the segment p0-p1 only touches free cells.

    Cell (r, c) covers [r-0.5, r+0.5] x [c-0.5, c+0.5]. The segment is checked
    at every cell-boundary crossing (both sides) and inside every cell it
    enters, so it cannot squeeze between two blocked cells touching at a corner.
    """
    p0 = np.asarray(p0, dtype=float)
    p1 = np.asarray(p1, dtype=float)
    d = p1 - p0
    # parameters where the segment crosses a cell boundary (k + 0.5) on either axis
    ts = [np.array([0.0, 1.0])]
    for axis in (0, 1):
        if d[axis] != 0:
            lo, hi = sorted((p0[axis], p1[axis]))
            ks = np.arange(np.ceil(lo - 0.5), np.floor(hi - 0.5) + 1) + 0.5
            ts.append((ks - p0[axis]) / d[axis])
    t = np.unique(np.clip(np.concatenate(ts), 0.0, 1.0))
    t = np.concatenate([t, (t[:-1] + t[1:]) / 2])[:, None]  # crossings and cell interiors
    pts = p0 + t * d
    rows, cols = mask.shape
    eps = 1e-6
    for dr in (-eps, eps):
        for dc in (-eps, eps):
            r = np.clip(np.rint(pts[:, 0] + dr), 0, rows - 1).astype(int)
            c = np.clip(np.rint(pts[:, 1] + dc), 0, cols - 1).astype(int)
            if np.any(mask[r, c] != walkable):
                return False
    return True


def shortcut_ok(mask, path, i: int, j: int, walkable: int = 0) -> bool:
    """True if path[i] -> path[j] can replace path[i..j] within the same homotopy class."""
    if j <= i + 1:
        return True
    if not _segment_free(mask, path[i], path[j], walkable):
        return False
    polygon = np.asarray(path[i:j + 1], dtype=float)  # closing edge is the shortcut
    return bool(empty(mask, polygon, walkable))


def string_pull(mask, path, walkable: int = 0) -> np.ndarray:
    """Greedy string pulling: from each anchor jump to the farthest vertex reachable
    by a valid shortcut (scanning forward until the first failure)."""
    mask = np.ascontiguousarray(mask, dtype=np.uint8)
    p = np.asarray(path).reshape(-1, 2)
    if len(p) <= 2:
        return p.copy()
    out = [0]
    i = 0
    while i < len(p) - 1:
        j = i + 1
        while j + 1 < len(p) and shortcut_ok(mask, p, i, j + 1, walkable):
            j += 1
        out.append(j)
        i = j
    return p[out].copy()


def douglas_peucker(path, epsilon: float, mask=None, walkable: int = 0) -> np.ndarray:
    """Douglas-Peucker simplification. With a mask, a segment is only accepted if it is a
    valid shortcut, so the result avoids obstacles and keeps the homotopy class."""
    p = np.asarray(path).reshape(-1, 2)
    if len(p) <= 2:
        return p.copy()
    m = None if mask is None else np.ascontiguousarray(mask, dtype=np.uint8)
    keep = np.zeros(len(p), dtype=bool)
    keep[0] = keep[-1] = True
    stack = [(0, len(p) - 1)]
    pf = p.astype(float)
    while stack:
        i, j = stack.pop()
        if j <= i + 1:
            continue
        a, b = pf[i], pf[j]
        ab = b - a
        norm = np.hypot(*ab)
        seg = pf[i + 1:j]
        if norm == 0:
            d = np.hypot(*(seg - a).T)
        else:
            d = np.abs(ab[0] * (seg[:, 1] - a[1]) - ab[1] * (seg[:, 0] - a[0])) / norm
        k = int(np.argmax(d)) + i + 1
        if d.max() > epsilon or (m is not None and not shortcut_ok(m, p, i, j, walkable)):
            keep[k] = True
            stack.extend([(i, k), (k, j)])
    return p[keep].copy()


def random_prune(mask, path, n_steps: int = 5000, walkable: int = 0,
                 rng: Optional[np.random.Generator] = None) -> np.ndarray:
    """Randomised triangle pruning from the original notebook, with a correct length.

    Repeatedly replaces a random sub-path by a Bresenham line when the region between
    them is empty and the result is shorter. Returns a cell sequence.
    """
    mask = np.ascontiguousarray(mask, dtype=np.uint8)
    rng = np.random.default_rng() if rng is None else rng
    p = np.asarray(path, dtype=np.int64).reshape(-1, 2)
    for _ in range(n_steps):
        if len(p) < 3:
            break
        i = int(rng.integers(0, len(p) - 2))
        j = int(rng.integers(i + 2, len(p)))
        line = np.array(list(bresenham(p[i], p[j])), dtype=np.int64)
        if np.any(mask[line[:, 0], line[:, 1]] != walkable):
            continue
        candidate = np.vstack([p[:i], line, p[j + 1:]])
        polygon = np.vstack([p[i:j + 1], line[::-1]]).astype(float)
        if path_length(candidate) < path_length(p) and empty(mask, polygon, walkable):
            p = candidate
    return p
