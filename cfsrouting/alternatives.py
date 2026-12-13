"""Alternative routes in distinct homotopy classes via the penalty method."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np

from ._core import Grid
from .homotopy import HomotopyLibrary


@dataclass
class Alternative:
    """One route found by ``penalty_alternatives``, representing its homotopy class."""

    path: np.ndarray       # (n, 2) cells (row, col)
    cost: float            # cost under the unpenalised weights
    stretch: float         # cost / cost of the shortest path
    iteration: int         # penalty round in which the class was found


@dataclass
class AlternativesResult:
    """Output of ``penalty_alternatives``."""

    alternatives: List[Alternative]  # one per homotopy class, sorted by cost
    iterations: int                  # penalty rounds actually run
    usage: np.ndarray = field(repr=False)  # mean edge weight after all rounds (bottleneck map)


def penalty_alternatives(
    grid: Grid,
    mask: np.ndarray,
    start,
    end,
    factor: float = 1.5,
    max_iter: int = 500,
    max_classes: Optional[int] = None,
    patience: Optional[int] = 100,
    max_stretch: Optional[float] = None,
    symmetric: bool = False,
    walkable: int = 0,
) -> AlternativesResult:
    """Find routes in distinct homotopy classes between start and end.

    Repeatedly computes the shortest path and multiplies the weights of its
    edges by ``factor``. A path is kept when it is not homotopic to any path
    kept before. Stops after ``max_iter`` rounds, after ``max_classes``
    classes, or after ``patience`` rounds without a new class.

    ``mask`` is the obstacle raster for the homotopy test (cells equal to
    ``walkable`` are free); for cost rasters use ``homotopy.mask_from_cost``.
    The grid's penalties are reset when the function returns. Alternatives
    whose stretch exceeds ``max_stretch`` are dropped. Results are sorted by
    cost.
    """
    if factor <= 1.0:
        raise ValueError("factor must be > 1")
    if tuple(np.shape(mask)) != tuple(grid.shape):
        raise ValueError(f"mask shape {np.shape(mask)} does not match grid shape {grid.shape}")
    grid.reset_weights()
    library = HomotopyLibrary(mask, walkable)
    found_at: List[int] = []
    since_new = 0
    it = 0
    for it in range(1, max_iter + 1):
        path = grid.shortest_path(start, end)
        if len(path) == 0:
            break
        if library.add(path):
            found_at.append(it)
            since_new = 0
            if max_classes is not None and len(library) >= max_classes:
                break
        else:
            since_new += 1
            if patience is not None and since_new >= patience:
                break
        grid.penalise(path, factor, symmetric)

    usage = grid.mean_weights()
    grid.reset_weights()

    costs = [grid.path_cost(p) for p in library]
    best = min(costs) if costs else np.inf
    alternatives = [
        Alternative(path=p, cost=c, stretch=(c / best if best > 0 else 1.0), iteration=i)
        for p, c, i in zip(library, costs, found_at)
    ]
    if max_stretch is not None:
        alternatives = [a for a in alternatives if a.stretch <= max_stretch]
    alternatives.sort(key=lambda a: a.cost)
    return AlternativesResult(alternatives=alternatives, iterations=it, usage=usage)


def bottleneck_map(grid: Grid, start, end, iterations: int = 200, factor: float = 1.5,
                   symmetric: bool = True, exclude_radius: float = 0.0) -> np.ndarray:
    """Raw usage map: mean edge weight per cell after ``iterations`` penalty rounds for one pair.

    High values mark cells that many penalised routes pass. Start and end cells lie on every
    route and dominate the raw values; cells within ``exclude_radius`` of them are set to NaN.
    For a normalised, multi-pair map with a shortest-path null model use
    ``cfsrouting.homotopy_bottleneck``. The grid's penalties are reset afterwards.
    """
    grid.reset_weights()
    for _ in range(iterations):
        path = grid.shortest_path(start, end)
        if len(path) == 0:
            break
        grid.penalise(path, factor, symmetric)
    usage = grid.mean_weights()
    grid.reset_weights()
    if exclude_radius > 0:
        rr, cc = np.ogrid[: usage.shape[0], : usage.shape[1]]
        for r0, c0 in (start, end):
            usage[(rr - r0) ** 2 + (cc - c0) ** 2 <= exclude_radius ** 2] = np.nan
    return usage
