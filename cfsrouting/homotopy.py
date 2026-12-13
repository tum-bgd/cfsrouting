"""Approximate homotopy test and a library of homotopy-class representatives.

Two paths with the same endpoints are treated as homotopic if the polygon
formed by the first path followed by the reversed second path contains no
blocked cell (scanline test in the C++ core). This is exact for simple paths
that do not cross each other; crossing or self-intersecting paths can be
misclassified.
"""
from __future__ import annotations

from typing import List, Optional

import numpy as np

from ._core import empty


def mask_from_cost(cost: np.ndarray) -> np.ndarray:
    """Blocked-cell mask (1 = blocked, 0 = free) for a float cost raster."""
    cost = np.asarray(cost, dtype=float)
    return (~np.isfinite(cost) | (cost <= 0)).astype(np.uint8)


def _as_path(path) -> np.ndarray:
    p = np.asarray(path, dtype=float)
    if p.ndim == 1:
        p = p.reshape(-1, 2)
    if p.ndim != 2 or p.shape[1] != 2:
        raise ValueError("path must be an (n, 2) array of (row, col)")
    return p


def same_homotopy(mask: np.ndarray, path_a, path_b, walkable: int = 0) -> bool:
    """True if path_a and path_b (same endpoints) enclose only walkable cells."""
    a, b = _as_path(path_a), _as_path(path_b)
    if len(a) == 0 or len(b) == 0:
        raise ValueError("paths must not be empty")
    if not (np.array_equal(a[0], b[0]) and np.array_equal(a[-1], b[-1])):
        raise ValueError("paths must share start and end")
    polygon = np.vstack([a, b[::-1]])
    return bool(empty(np.ascontiguousarray(mask, dtype=np.uint8), polygon, walkable))


class HomotopyLibrary:
    """Keeps one representative path per (approximate) homotopy class."""

    def __init__(self, mask: np.ndarray, walkable: int = 0):
        self.mask = np.ascontiguousarray(mask, dtype=np.uint8)
        self.walkable = walkable
        self.representatives: List[np.ndarray] = []

    def classify(self, path) -> Optional[int]:
        """Index of the class the path belongs to, or None if it is new."""
        for i, rep in enumerate(self.representatives):
            if same_homotopy(self.mask, path, rep, self.walkable):
                return i
        return None

    def add(self, path) -> bool:
        """Add the path if it opens a new class. Returns True if it was added."""
        if self.classify(path) is not None:
            return False
        self.representatives.append(np.asarray(path).reshape(-1, 2).copy())
        return True

    def __len__(self) -> int:
        return len(self.representatives)

    def __iter__(self):
        return iter(self.representatives)
