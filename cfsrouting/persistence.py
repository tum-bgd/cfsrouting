"""Persistent alternative routes on continuous cost surfaces (DEM, slope, resistance).

On a continuous cost raster no cell is blocked, the free space has no holes and every
route is homotopic to every other, so ``penalty_alternatives`` returns a single class.
This module defines alternatives through the **sublevel filtration** of the cost raster
instead of a fixed obstacle mask.

Definitions
-----------
For a level tau, the free space is F_tau = {c : cost(c) <= tau}; cells above tau are
obstacles. As tau decreases, obstacles grow, so homotopy in F_tau gets finer.

- The **height** of a route r is h(r) = max cost along r. The route lies in F_tau for
  tau >= h(r).
- The **separation** of two routes r, s with the same endpoints is
  M(r, s) = max cost over the region enclosed by the loop r + reversed(s) (the even-odd
  fill used by ``same_homotopy``, plus the cells of both routes). The two routes are
  non-homotopic in F_tau exactly when some enclosed cell is above tau, i.e. tau < M(r, s).
- r and s are therefore **distinct alternatives at level tau** for every tau in the
  interval [max(h(r), h(s)), M(r, s)). Its length

      p(r, s) = M(r, s) - max(h(r), h(s))  >= 0

  is the **persistence** of the pair: how much higher the terrain between the two routes
  rises than the highest point either route has to cross. A massif between two valleys
  gives a large p, a bump or DEM noise between two nearly identical routes gives p ~ 0.
- Routes are ranked by cost (elder rule: the cheaper route is the elder). A route's
  persistence is its smallest p against every cheaper route kept so far; the cheapest
  route has infinite persistence. A route is kept when its persistence is at least
  ``min_persistence`` (or its ``ratio`` M / max(h) at least ``min_ratio``).

For a binary obstacle raster (blocked = inf, free = constant), M is inf when the routes
enclose an obstacle and equals the free cost otherwise, so the definition reduces to the
ordinary homotopy classes of ``penalty_alternatives``.

The separation test shares the limits of ``same_homotopy``: it is a parity test, exact
for non-crossing routes.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence

import numpy as np

from ._core import Grid, fill


@dataclass
class PersistentAlternative:
    """One route kept by ``persistent_alternatives``."""

    path: np.ndarray        # (n, 2) cells (row, col)
    cost: float             # route cost on the unpenalised grid
    stretch: float          # cost / cost of the cheapest route
    height: float           # h: maximum cell cost along the route
    persistence: float      # min over cheaper kept routes of M - max(h, h_other); inf for the first
    ratio: float            # min over cheaper kept routes of M / max(h, h_other); inf for the first
    birth: float            # top of the level interval in which the route is a distinct alternative
    death: float            # bottom of that interval (= max height of the route and its closest elder)
    elder: Optional[int]    # index (into alternatives) of the cheaper route it is least separated from


@dataclass
class PersistentAlternativesResult:
    """Output of ``persistent_alternatives``."""

    alternatives: List[PersistentAlternative]           # kept routes, sorted by cost
    candidates: int                                     # distinct candidate routes examined
    separation: np.ndarray = field(repr=False)          # M between kept routes (k x k, inf on diagonal)
    diagram: Optional[np.ndarray] = field(default=None, repr=False)
    # with return_diagram=True: (m, 3) rows of (cost, death, birth), one per candidate after the
    # cheapest, against all cheaper candidates; birth - death is the threshold-free persistence


def route_height(cost: np.ndarray, path) -> float:
    """Maximum cell cost along a route (the level above which the route is feasible)."""
    p = np.asarray(path, dtype=np.int64).reshape(-1, 2)
    return float(np.max(cost[p[:, 0], p[:, 1]]))


def separation(cost: np.ndarray, path_a, path_b) -> float:
    """M(a, b): maximum cost over the region enclosed by path_a and the reversed path_b,
    including the cells of both paths. inf or NaN cells count as inf (blocked at every level).
    The paths must share start and end."""
    a = np.asarray(path_a, dtype=float).reshape(-1, 2)
    b = np.asarray(path_b, dtype=float).reshape(-1, 2)
    if not (np.array_equal(a[0], b[0]) and np.array_equal(a[-1], b[-1])):
        raise ValueError("paths must share start and end")
    both = np.vstack([a, b])
    r0, c0 = both.min(axis=0).astype(np.int64)
    r1, c1 = both.max(axis=0).astype(np.int64) + 1
    window = cost[r0:r1, c0:c1]  # the enclosed region lies in the bounding box of the loop
    window = np.where(np.isfinite(window) & (window > 0), window, np.inf)
    region = np.zeros(window.shape, np.uint8)
    offset = np.array([r0, c0], dtype=float)
    fill(region, np.vstack([a, b[::-1]]) - offset)
    for p in (a, b):
        q = (p - offset).astype(np.int64)
        region[q[:, 0], q[:, 1]] = 1
    return float(np.max(window[region.astype(bool)]))


def _candidates(grid: Grid, start, end, factor: float, max_iter: int) -> List[np.ndarray]:
    """Distinct routes from the penalty method (penalties are reset afterwards)."""
    seen = set()
    out: List[np.ndarray] = []
    grid.reset_weights()
    try:
        for _ in range(max_iter):
            path = grid.shortest_path(start, end)
            if len(path) == 0:
                break
            key = path.tobytes()
            if key not in seen:
                seen.add(key)
                out.append(path)
            grid.penalise(path, factor, True)
    finally:
        grid.reset_weights()
    return out


def persistent_alternatives(
    cost: np.ndarray,
    start,
    end,
    min_persistence: float = 0.0,
    min_ratio: Optional[float] = None,
    max_stretch: Optional[float] = None,
    max_alternatives: Optional[int] = None,
    factor: float = 1.5,
    max_iter: int = 200,
    levels: Optional[Sequence[float]] = None,
    neighbourhood: int = 8,
    corner_cutting: bool = False,
    return_diagram: bool = False,
) -> PersistentAlternativesResult:
    """Alternative routes on a continuous cost raster, kept by topological persistence.

    Candidates are generated with the penalty method on the full cost raster and, for each
    value in ``levels``, on the raster with all cells above that level blocked (this finds
    routes that keep below a given height). Candidates are processed cheapest first; a route
    is kept if its persistence against every cheaper kept route is ``> min_persistence``
    (strictly, so a route equal to an elder is never kept) and, if given, its ratio is
    ``>= min_ratio``. ``max_stretch`` drops routes longer than that multiple of the cheapest,
    ``max_alternatives`` stops after that many routes. See the module docstring for the
    definitions.

    ``return_diagram=True`` also returns the persistence diagram of all candidates (each against
    every cheaper candidate, independent of the thresholds). A large gap between noise near the
    diagonal and a few far points is the natural choice for ``min_persistence``. It costs
    O(m^2) separation tests for m candidates.
    """
    cost = np.asarray(cost, dtype=float)
    if cost.ndim != 2:
        raise ValueError("cost must be a 2D raster")
    if factor <= 1.0:
        raise ValueError("factor must be > 1")
    base = Grid.from_cost(cost, neighbourhood, corner_cutting)

    candidates = _candidates(base, start, end, factor, max_iter)
    for tau in levels or ():
        capped = np.where(cost <= tau, cost, np.inf)
        g = Grid.from_cost(capped, neighbourhood, corner_cutting)
        if not (g.passable(tuple(start)) and g.passable(tuple(end))):
            continue
        candidates += _candidates(g, start, end, factor, max_iter)
    # de-duplicate across runs, then rank by true cost (elder rule)
    unique = {p.tobytes(): p for p in candidates}
    ranked = sorted(((base.path_cost(p), p) for p in unique.values()), key=lambda t: t[0])
    if not ranked:
        return PersistentAlternativesResult([], 0, np.zeros((0, 0)))
    best = ranked[0][0]

    kept: List[PersistentAlternative] = []
    for c, p in ranked:
        stretch = c / best if best > 0 else 1.0
        if max_stretch is not None and stretch > max_stretch:
            break
        h = route_height(cost, p)
        pers, rat, birth, death, elder = np.inf, np.inf, np.inf, h, None
        for i, k in enumerate(kept):
            m = separation(cost, p, k.path)
            floor = max(h, k.height)
            pi = m - floor
            ri = m / floor if floor > 0 else np.inf
            if pi < pers:
                pers, rat, birth, death, elder = pi, ri, m, floor, i
        if kept and not pers > min_persistence:
            continue
        if kept and min_ratio is not None and rat < min_ratio:
            continue
        kept.append(PersistentAlternative(p, c, stretch, h, pers, rat, birth, death, elder))
        if max_alternatives is not None and len(kept) >= max_alternatives:
            break

    diagram = None
    if return_diagram:
        rows = []
        for i in range(1, len(ranked)):
            c, p = ranked[i]
            h = route_height(cost, p)
            best_row = (c, h, np.inf)
            for _, q in ranked[:i]:
                floor = max(h, route_height(cost, q))
                m = separation(cost, p, q)
                if m - floor < best_row[2] - best_row[1]:
                    best_row = (c, floor, m)
            rows.append(best_row)
        diagram = np.array(rows, dtype=float).reshape(-1, 3)

    n = len(kept)
    sep = np.full((n, n), np.inf)
    for i in range(n):
        for j in range(i + 1, n):
            sep[i, j] = sep[j, i] = separation(cost, kept[i].path, kept[j].path)
    return PersistentAlternativesResult(kept, len(ranked), sep, diagram)
