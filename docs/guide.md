# cfsrouting user guide

`cfsrouting` computes routes through free space represented as a raster: shortest paths,
alternative routes that pass obstacles on different sides (distinct homotopy classes), routes
simplified within their class, and bottleneck maps. The core is C++ (pybind11), and the rest is
Python. Background and implementation notes are in [docs.md](docs.md). A worked example with
figures is in [simplification.md](simplification.md).

## Install

```
pip install .                 # needs a C++17 compiler, nothing else
pip install ".[geo]"          # + rasterio, shapely for GeoTIFF / vector I/O
pip install -e ".[test]"      # development install; run `pytest`
```

## Conventions

- **Cells** are `(row, col)` pairs. Paths are `(n, 2)` integer arrays of cells. To plot a path
  over `imshow(raster)`, use `plot(path[:, 1], path[:, 0])`.
- **Masks** are 2D `uint8` rasters. Cells equal to `walkable` (default 0) are free, and all
  others are blocked. Helper rasters such as `HomotopyLibrary`'s use 0 = free, 1 = blocked.
- **Cost rasters** are 2D float rasters. `inf`, `NaN` and values `<= 0` are blocked.
- **Edge weights.** A move from cell u to a neighbour v costs
  `step_length * (cost_u + cost_v) / 2 * multiplier`. The step length is 1 for orthogonal moves
  and √2 for diagonal ones. The multiplier starts at 1 and is changed by `penalise`. Masks use
  cost 1.
- **Neighbourhood** is 8 (default) or 4. Diagonal moves between two blocked cells that touch at a
  corner are forbidden unless `corner_cutting=True`.

## Workflows

### Shortest path

```python
import numpy as np
import cfsrouting as cfs

mask = np.zeros((100, 150), np.uint8)
mask[30:50, 30:80] = 1
grid = cfs.Grid.from_mask(mask)                 # or cfs.Grid.from_cost(cost)
path = grid.shortest_path((5, 5), (95, 145))    # A*; (0, 2) array if unreachable
cost = grid.path_cost(path)
dist = grid.shortest_path_tree((5, 5))          # Dijkstra distance raster (inf = unreachable)
other = grid.path_to((60, 10))                  # path from the same tree
```

### Alternative routes, one per homotopy class

```python
res = cfs.penalty_alternatives(grid, mask, (5, 5), (95, 145),
                               factor=1.5,       # edge penalty per round (> 1)
                               max_iter=500,     # hard limit on rounds
                               patience=100,     # stop after this many rounds without a new class
                               max_classes=None, # stop after this many classes
                               max_stretch=1.5)  # drop routes > 1.5 x the shortest
for alt in res.alternatives:                     # sorted by cost
    alt.path, alt.cost, alt.stretch, alt.iteration
res.usage                                        # mean edge weight after all rounds
```

For a cost raster with blocked cells (inf, NaN, <= 0), pass `cfs.mask_from_cost(cost)` as the
mask. The grid's penalties are reset when the function returns. On a continuous cost raster such
as a DEM-derived slope cost, no cell is blocked, every route is homotopic to every other, and this
function returns a single route. Use persistent alternatives (next section) instead.

### Persistent alternatives on continuous cost rasters (DEM)

On a continuous surface, an "obstacle" is terrain that is expensive *relative to the routes*.
`persistent_alternatives` sweeps all obstacle levels at once (the sublevel filtration of the
cost raster: cells with cost > tau are blocked at level tau):

- **height** h(r): the maximum cell cost along route r. The route exists at levels tau >= h(r).
- **separation** M(r, s): the maximum cost over the region enclosed by r and s. The routes are
  in different homotopy classes at level tau exactly when tau < M(r, s).
- **persistence** p(r, s) = M(r, s) - max(h(r), h(s)): the length of the level interval in which
  both routes exist and are distinct. A massif between two valleys gives a large p, DEM noise
  or a small bump gives p close to 0, and parallel routes on the same slope give p = 0.

Candidates come from the penalty method; they are ranked by cost (the cheaper route is the
elder), and a route is kept if its persistence against every cheaper kept route exceeds
`min_persistence`. With blocked cells set to inf, M is inf whenever an obstacle lies between
two routes, so this reduces to ordinary homotopy classes.

```python
res = cfs.persistent_alternatives(cost, start, end,
                                  min_persistence=100,  # in cost units; or min_ratio=M/h
                                  max_stretch=1.5,
                                  levels=None,          # extra candidate runs with cost > level blocked
                                  return_diagram=True)
for alt in res.alternatives:                            # sorted by cost
    alt.path, alt.cost, alt.stretch, alt.height, alt.persistence, alt.birth, alt.death, alt.elder
res.separation                                           # M between kept routes
res.diagram                                              # (cost, death, birth) for every candidate
```

To choose `min_persistence`, look at `res.diagram`: noise lies near the diagonal
(birth close to death), and real alternatives stand out with a gap. On a synthetic DEM with a
300 m hill and Gaussian noise (`tests/test_persistence.py`), the route around the other side of
the hill has persistence 407 and the strongest noise route 49. `separation(cost, a, b)` and
`route_height(cost, path)` are available for single pairs.

### Homotopy test

```python
cfs.same_homotopy(mask, path_a, path_b)          # paths must share start and end
lib = cfs.HomotopyLibrary(mask)
lib.add(path)                                    # True if it opened a new class
lib.classify(path)                               # index of its class, or None
```

The test fills the polygon `path_a + reversed(path_b)` and checks that it contains no blocked
cell. It is exact when the two paths do not cross each other. In general, it decides whether the
loop winds around every obstacle an even number of times (see [docs.md](docs.md#a-counter-example-as-a-warning)).

### Simplification within the homotopy class

```python
poly = cfs.string_pull(mask, path)               # greedy: farthest valid shortcut from each vertex
poly = cfs.douglas_peucker(path, 2.0, mask=mask) # DP; with a mask it never leaves the class
cfs.path_length(poly)                            # Euclidean length in cells
from cfsrouting.simplify import random_prune     # randomised variant from the original notebook
```

A shortcut is accepted only if the straight segment touches no blocked cell and the region between
segment and original sub-path is empty. The results are polylines, which are subsets of the path's
vertices, not cell sequences.

### Bottleneck map

```python
res = cfs.homotopy_bottleneck(grid, mask,
                              n_pairs=50,   # N sampled start-goal pairs (or pairs=[...])
                              k=4,          # homotopy-distinct routes per pair
                              radius=3,     # ignore cells this close to a pair's start/goal
                              seed=0)
res.score      # b_k: mean per-pair fraction of the k routes through each cell, in [0, 1]
res.baseline   # b_1: the same with shortest paths only (sampled betweenness, null model)
res.ratio      # b_k / b_1: ~1 = unavoidable for alternatives (bottleneck), ~1/k = plain centrality
res.excess     # b_k - b_1: > 0 where alternatives go but shortest paths do not
res.pairs, res.routes_per_pair
```

For each pair p, the penalty method finds up to k homotopy-distinct routes (k_p of them). Cells
within `radius` of p's start or goal are not counted, and every other cell scores
(routes of p through it) / k_p. Averaging over the N pairs gives `score`. Running the same
with only the shortest path (k = 1) gives `baseline`. A door that every route between two rooms
must use gets `ratio` 1. A cell in open space that the shortest path happens to cross gets about
1/k, because the alternatives avoid it. Pass `min_baseline` (for example 2 / N) to hide noisy
ratios in cells that shortest paths rarely use. Bottlenecks several cells wide spread their score
over those cells.

`cfs.sample_pairs(grid, n, min_distance, rng)` gives the sampling on its own.
`cfs.bottleneck_map(grid, start, end, ...)` is the older raw usage map for one pair (the mean edge
weight after repeated penalties). Its `exclude_radius` sets the endpoint cells to NaN.

### Georeferenced rasters

```python
from cfsrouting.geo import GeoGrid, rasterize

gg = GeoGrid.from_raster("cost.tif")                     # cost mode, nodata = blocked
gg = GeoGrid.from_raster("landcover.tif", walkable=3)    # mask mode
gg = GeoGrid.from_array(slope, transform, crs, cost_fn=lambda s: 1 + s / 5)

route_xy = gg.shortest_path((x0, y0), (x1, y1))          # world coordinates in and out
res = gg.alternatives((x0, y0), (x1, y1), factor=2.0)    # paths in cells
gg.to_geojson([a.path for a in res.alternatives])        # FeatureCollection in the raster CRS
gg.to_linestring(path)                                   # shapely LineString
gg.write_raster("usage.tif", res.usage)                  # same georeference
gg.to_world(cells), gg.to_cell(xy)                       # cell centres <-> world coordinates
mask = rasterize(building_polygons, (rows, cols), transform)  # vector -> uint8 obstacle mask
```

`transform` is an `affine.Affine` (as in rasterio) or the six numbers `(a, b, c, d, e, f)` with
`x = a*col + b*row + c` and `y = d*col + e*row + f`.

## API reference

### `cfsrouting.Grid` (C++)

| Member | Description |
|---|---|
| `Grid.from_mask(mask, walkable=0, neighbourhood=8, corner_cutting=False)` | Grid from a label raster. |
| `Grid.from_cost(cost, neighbourhood=8, corner_cutting=False)` | Grid from a float cost raster. |
| `shape`, `neighbourhood`, `corner_cutting` | Read-only properties. |
| `passable(cell)` | Cell inside the raster and not blocked. |
| `shortest_path(start, end, astar=True)` | Shortest path as `(n, 2)`; `(0, 2)` if unreachable. |
| `shortest_path_tree(start)` | One-to-all Dijkstra. Returns the distance raster and caches the tree. |
| `path_to(end)` | Path from the cached tree. Raises `RuntimeError` if there is none. |
| `path_cost(path)` | Sum of current edge weights; `inf` if the path is not a walk of neighbouring free cells. |
| `penalise(path, factor, symmetric=False)` | Multiply the weights along the path (also in reverse if `symmetric`). |
| `reset_weights()` | Remove all penalties. |
| `mean_weights()` | Mean outgoing edge weight per cell (0 for blocked cells). |

A `Grid` is not thread-safe. Searches release the GIL, so use one `Grid` per thread.

### Python functions

| Function | Module | Description |
|---|---|---|
| `penalty_alternatives(grid, mask, start, end, ...)` | `alternatives` | Routes in distinct homotopy classes. Returns `AlternativesResult` with `alternatives` (list of `Alternative`), `iterations` and `usage`. |
| `homotopy_bottleneck(grid, mask, n_pairs=50, k=4, radius=3, seed=None, pairs=None, ...)` | `bottleneck` | Normalised bottleneck map. Returns `BottleneckResult` (`score`, `baseline`, `ratio`, `excess`, `pairs`, `routes_per_pair`). |
| `sample_pairs(grid, n_pairs, min_distance=0, rng=None)` | `bottleneck` | Random connected start-goal pairs. |
| `bottleneck_map(grid, start, end, iterations, factor, symmetric=True, exclude_radius=0)` | `alternatives` | Raw usage raster for one pair after repeated penalties. |
| `same_homotopy(mask, path_a, path_b, walkable=0)` | `homotopy` | Approximate homotopy test. |
| `HomotopyLibrary(mask, walkable=0)` | `homotopy` | `add`, `classify`, `representatives`, `len()`, iteration. |
| `mask_from_cost(cost)` | `homotopy` | 1 where a cost raster is blocked. |
| `persistent_alternatives(cost, start, end, min_persistence=0, min_ratio=None, max_stretch=None, ...)` | `persistence` | Alternatives on continuous cost rasters, kept by persistence. Returns `PersistentAlternativesResult` (`alternatives` as a list of `PersistentAlternative`, `candidates`, `separation`, `diagram`). |
| `separation(cost, path_a, path_b)` | `persistence` | Maximum cost in the region enclosed by two routes. |
| `route_height(cost, path)` | `persistence` | Maximum cell cost along a route. |
| `string_pull(mask, path, walkable=0)` | `simplify` | Greedy string pulling within the class. |
| `douglas_peucker(path, epsilon, mask=None, walkable=0)` | `simplify` | Douglas-Peucker, homotopy-constrained with a mask. |
| `random_prune(mask, path, n_steps, walkable=0, rng=None)` | `simplify` | Randomised triangle pruning; returns a cell sequence. |
| `path_length(path)` | `simplify` | Sum of segment lengths. |
| `bresenham(p0, p1)` | `simplify` | Cells on a Bresenham line. |
| `shortcut_ok(mask, path, i, j, walkable=0)` | `simplify` | Whether `path[i] -> path[j]` is a valid shortcut. |
| `empty(image, points, allowed=0)` | core | True if all cells in the polygon equal `allowed`. |
| `fill(image, points)` | core | Set cells in the polygon to 1 (in place; `image` must be `uint8`). |
| `GeoGrid`, `rasterize` | `geo` | See *Georeferenced rasters* above. |

### Legacy handle API

These functions are kept so that older scripts run unchanged. New code should use `Grid`.

| Function | Equivalent |
|---|---|
| `graphFromBitmap(image, walkable=0, corner_cutting=False)` → handle | `Grid.from_mask` |
| `dijkstra(handle, start)` | `Grid.shortest_path_tree` |
| `getpath(handle, end, penalty=1.0, symmetric=False)` → flat `uint32` array | `Grid.path_to` + `Grid.penalise` |
| `getweights(handle, weights)` (fills a float64 array) | `Grid.mean_weights` |
| `freeGraph(handle)` | (garbage collection) |

## Limitations

- The homotopy test is a parity (homology mod 2) test. It is exact for non-crossing paths only.
  The separation in `persistent_alternatives` uses the same fill and has the same limit.
- `penalty_alternatives` needs blocked cells. On a continuous cost raster it returns one route;
  use `persistent_alternatives`. Its persistence is in cost units, so it depends on the cost
  function (for example slope squared amplifies DEM noise); smooth the DEM or use `min_ratio`.
- Raster paths are metrically distorted: 8-neighbour paths can be up to about 8% longer than the
  Euclidean geodesic. Use `string_pull` for length estimates.
- The penalty method does not guarantee that every homotopy class is found. Its result depends
  on `factor`, `patience` and `max_iter`.
- Single-layer 2D grids only. There are no multi-level buildings or 3D grids.
- Landmark-based search (ALT) is not implemented.

## Development

- Code layout:
  - `src/cfs/*.hpp`: header-only C++ core (grid graph, search, penalty, scanline).
  - `src/bindings.cpp`: pybind11 bindings.
  - `cfsrouting/*.py`: Python layer (`homotopy`, `alternatives`, `bottleneck`, `simplify`, `geo`).
  - `tests/`: pytest suite.
- CI (`.github/workflows/`) runs the tests on Linux, macOS and Windows, executes the notebooks,
  and builds wheels. Tag `v*` to build the full set of wheels. Linux wheels are built in
  `manylinux_2_28` containers (modern GCC). `ci/check_gcc.sh` stops the build if GCC is older
  than 10, and `PIP_ONLY_BINARY=numpy` stops pip from compiling NumPy from source.
- `tests/test_docs.py` checks that every public function appears in this guide.
