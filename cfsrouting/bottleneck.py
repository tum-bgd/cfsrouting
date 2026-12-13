"""Normalised bottleneck maps from homotopy-distinct alternative routes.

The raw penalty usage map (``alternatives.bottleneck_map``) is dominated by the
start and end cells, which lie on every route, and it mixes "many routes pass
here" with "the shortest path passes here". ``homotopy_bottleneck`` removes both
effects:

1. **Pair sampling.** Scores are averaged over N start-goal pairs (sampled
   uniformly from free, mutually reachable cells, or given explicitly), in the
   spirit of sampled betweenness centrality.
2. **Endpoint exclusion and per-pair normalisation.** For each pair, the k
   homotopy-distinct routes are computed with the penalty method. Cells within
   ``radius`` of the pair's start or goal do not count. Every other cell scores
   (number of the pair's routes through it) / k_p, where k_p is the number of
   routes found for the pair (at most k). The map is the mean over pairs:

       b_k(c) = (1/N) * sum_p  |{routes of p through c}| / k_p   in [0, 1]

3. **Null model.** The same score with plain shortest paths only (k = 1) is the
   sampled shortest-path betweenness b_1. ``ratio = b_k / b_1`` is close to 1
   where the alternatives cannot avoid a cell that shortest paths use (a true
   bottleneck) and close to 1/k where alternatives spread out (plain
   centrality). ``excess = b_k - b_1`` is the additive contrast; cells that only
   alternatives use have positive excess and an undefined ratio.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

import numpy as np

from ._core import Grid
from .alternatives import penalty_alternatives

Cell = Tuple[int, int]


@dataclass
class BottleneckResult:
    """Output of ``homotopy_bottleneck``. All rasters have the grid's shape."""

    score: np.ndarray        # b_k: mean per-pair fraction of alternative routes through each cell
    baseline: np.ndarray     # b_1: the same with shortest paths only (null model)
    ratio: np.ndarray = field(repr=False)   # score / baseline, NaN where baseline <= min_baseline
    excess: np.ndarray = field(repr=False)  # score - baseline
    pairs: List[Tuple[Cell, Cell]] = field(default_factory=list)  # pairs used
    routes_per_pair: List[int] = field(default_factory=list)      # k_p for each pair


def sample_pairs(grid: Grid, n_pairs: int, min_distance: float = 0.0,
                 rng: Optional[np.random.Generator] = None, max_tries: int = 100) -> List[Tuple[Cell, Cell]]:
    """Sample ``n_pairs`` start-goal pairs of free cells that are connected and at least
    ``min_distance`` cells apart (Euclidean). Raises ``ValueError`` if too few are found."""
    rng = np.random.default_rng() if rng is None else rng
    rows, cols = grid.shape
    free = np.array([(r, c) for r in range(rows) for c in range(cols) if grid.passable((r, c))])
    if len(free) < 2:
        raise ValueError("the grid has fewer than two free cells")
    pairs: List[Tuple[Cell, Cell]] = []
    tries = 0
    while len(pairs) < n_pairs and tries < n_pairs * max_tries:
        tries += 1
        a, b = free[rng.choice(len(free), size=2, replace=False)]
        if np.hypot(*(a - b)) < min_distance:
            continue
        s, t = (int(a[0]), int(a[1])), (int(b[0]), int(b[1]))
        if len(grid.shortest_path(s, t)) == 0:
            continue
        pairs.append((s, t))
    if len(pairs) < n_pairs:
        raise ValueError(f"found only {len(pairs)} connected pairs; lower min_distance or n_pairs")
    return pairs


def _endpoint_mask(shape, start: Cell, end: Cell, radius: float) -> np.ndarray:
    rr, cc = np.ogrid[: shape[0], : shape[1]]
    near = np.zeros(shape, dtype=bool)
    for r0, c0 in (start, end):
        near |= (rr - r0) ** 2 + (cc - c0) ** 2 <= radius ** 2
    return near


def _route_fraction(shape, routes: Sequence[np.ndarray], exclude: np.ndarray) -> np.ndarray:
    """Fraction of `routes` passing each cell (a route counts once per cell)."""
    out = np.zeros(shape, dtype=float)
    if not routes:
        return out
    for path in routes:
        idx = np.unique(np.ravel_multi_index((path[:, 0], path[:, 1]), shape))
        out.flat[idx] += 1.0
    out /= len(routes)
    out[exclude] = 0.0
    return out


def homotopy_bottleneck(
    grid: Grid,
    mask: np.ndarray,
    n_pairs: int = 50,
    k: int = 4,
    radius: float = 3.0,
    seed: Optional[int] = None,
    pairs: Optional[Sequence[Tuple[Cell, Cell]]] = None,
    min_distance: Optional[float] = None,
    factor: float = 2.0,
    max_iter: int = 300,
    patience: int = 60,
    symmetric: bool = False,
    walkable: int = 0,
    min_baseline: float = 0.0,
) -> BottleneckResult:
    """Normalised bottleneck map from k homotopy-distinct routes per sampled pair.

    Parameters
    ----------
    grid, mask : the routing grid and its obstacle mask (cells equal to ``walkable`` are free;
        for cost rasters use ``mask_from_cost``).
    n_pairs : number of start-goal pairs N to sample (ignored if ``pairs`` is given).
    k : maximum number of homotopy-distinct routes per pair.
    radius : cells within this Euclidean distance of a pair's start or goal are not counted.
    seed : seed for pair sampling.
    pairs : explicit list of ((row, col), (row, col)) pairs instead of sampling.
    min_distance : minimum start-goal distance for sampled pairs (default ``2 * radius + 1``).
    factor, max_iter, patience, symmetric : passed to ``penalty_alternatives``.
    min_baseline : ``ratio`` is NaN where ``baseline <= min_baseline``. A small positive value
        (for example 2 / N) suppresses noisy ratios in cells that shortest paths rarely use.

    Returns a ``BottleneckResult`` with ``score`` (b_k), ``baseline`` (b_1), ``ratio`` and
    ``excess``. See the module docstring for the definitions. The grid's penalties are reset.
    """
    if k < 1:
        raise ValueError("k must be >= 1")
    if tuple(np.shape(mask)) != tuple(grid.shape):
        raise ValueError(f"mask shape {np.shape(mask)} does not match grid shape {grid.shape}")
    shape = tuple(grid.shape)
    if pairs is None:
        if n_pairs < 1:
            raise ValueError("n_pairs must be >= 1")
        md = 2 * radius + 1 if min_distance is None else min_distance
        pairs = sample_pairs(grid, n_pairs, md, np.random.default_rng(seed))
    pairs = [((int(s[0]), int(s[1])), (int(t[0]), int(t[1]))) for s, t in pairs]
    if not pairs:
        raise ValueError("no pairs given")

    score = np.zeros(shape)
    baseline = np.zeros(shape)
    routes_per_pair: List[int] = []
    for s, t in pairs:
        exclude = _endpoint_mask(shape, s, t, radius)
        grid.reset_weights()
        shortest = grid.shortest_path(s, t)
        if len(shortest) == 0:
            routes_per_pair.append(0)
            continue
        baseline += _route_fraction(shape, [shortest], exclude)
        if k == 1:
            routes = [shortest]
        else:
            res = penalty_alternatives(grid, mask, s, t, factor=factor, max_iter=max_iter,
                                       max_classes=k, patience=patience, symmetric=symmetric,
                                       walkable=walkable)
            routes = [a.path for a in res.alternatives]
        routes_per_pair.append(len(routes))
        score += _route_fraction(shape, routes, exclude)
    grid.reset_weights()

    n = len(pairs)
    score /= n
    baseline /= n
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(baseline > min_baseline, score / baseline, np.nan)
    return BottleneckResult(score=score, baseline=baseline, ratio=ratio, excess=score - baseline,
                            pairs=list(pairs), routes_per_pair=routes_per_pair)
