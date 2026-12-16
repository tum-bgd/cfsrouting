# Cellular Free Space Routing Package
This Python package provides constrained free space routing in a simple, clean and efficient implementation. For installation and the API, see the [user guide](guide.md).

You can compute alternative paths up to homotopy (relaxed to a simpler relation that equals homotopy for non-crossing paths) on 2D raster maps, indoors and outdoors.

# Background
Constrained Free Space in computational geometry is usually organized as a graph of obstacles, but for navigation purposes beyond pure geometry, this is not a good idea, as many relevant properties (speed, surface parameters, etc.) belong to the navigation space itself. Therefore, for quite some time we have followed a data model in which a bitmap (occupied vs. non-occupied) is being used to represent constrained 2D space.

For higher-dimensional space, we could use voxels, but we feel that this is easily becoming inefficient, therefore, we take larger navigation mesh elements of arbitrary compact shape (maybe 3D boxes represented with two corner coordinates) and interconnect these navigation cells.

For this package, however, our cells are the pixels of a raster and the interconnection is given by an eight-neighbour (or four-neighbour) system in which each pixel is connected to its adjacent pixels unless they represent non-walkable occupied space.

This package is a C++ extension to Python with a small Python layer on top:

- Given a raster (a uint8 mask or a float cost raster), build an implicit grid graph (`Grid.from_mask`, `Grid.from_cost`)
- Given two cells, compute the shortest path with A* or a one-to-all Dijkstra tree (`Grid.shortest_path`, `Grid.shortest_path_tree`)
- Given two paths, decide whether they are homotopic by testing whether the polygon spanned by them is empty (`same_homotopy`)
- Given two cells, run the penalty algorithm to collect one route per homotopy class (`penalty_alternatives`) and a bottleneck map (`bottleneck_map`)
- On continuous cost rasters without blocked cells (DEM, slope, resistance), keep the alternatives that persist over a range of obstacle levels (`persistent_alternatives`, see the [user guide](guide.md))
- Simplify a route within its homotopy class (`string_pull`, `douglas_peucker` with a mask)
- Work in world coordinates on GeoTIFFs (`cfsrouting.geo.GeoGrid`)

Landmark-based search (ALT) is not implemented.

# Usage example

```python
import numpy as np
import cfsrouting as cfs

m = np.zeros((100, 130), np.uint8)
m[30:50, 30:50] = 1
m[70:90, 90:110] = 1
grid = cfs.Grid.from_mask(m)
res = cfs.penalty_alternatives(grid, m, (5, 5), (95, 125), factor=2.0)
routes = [cfs.string_pull(m, a.path) for a in res.alternatives]
```

See [the simplification notebook](simplification.md) for the full example with figures.

# A Counter-Example as a Warning

The emptiness test fills the loop formed by the two paths with the even-odd rule. It therefore
decides whether the loop winds around every obstacle an **even** number of times (homology
mod 2), not whether the winding numbers are zero. For two paths that do not cross, the loop is
simple and the two notions agree: on 8 random maps, every simple loop is classified exactly
like the winding-number test (`tests/test_homotopy_validation.py`). A loop that winds twice
around an obstacle, which needs self-crossing paths, is reported as empty although the paths
are not homotopic (`test_counterexample_even_winding_is_not_detected`). Like any homology
test, it also cannot separate loops that are homologous but not homotopic around several
obstacles.

# Implementation Details
## Graph Representation
The graph is implicit (`src/cfs/grid_graph.hpp`): the neighbours of a cell are computed on the fly
from a 4- or 8-neighbourhood, so no edge list is stored. The input is either a mask
(`Grid.from_mask(mask, walkable=0)`) or a float cost raster (`Grid.from_cost(cost)`, where inf,
NaN or values <= 0 are blocked). A move from u to v costs `step_length * (cost_u + cost_v) / 2`,
with step length 1 or $\sqrt{2}$, times a per-edge multiplier that the penalty method changes.
Multipliers are allocated only when the first penalty is applied. Diagonal moves between two
blocked cells that touch at a corner are not allowed unless `corner_cutting=True`.

## Shortest Path
`Grid.shortest_path(start, end)` runs A* with an octile (8-neighbourhood) or Manhattan
(4-neighbourhood) heuristic, scaled by the cheapest cell cost and edge multiplier so it stays
admissible. `Grid.shortest_path_tree(start)` runs a one-to-all Dijkstra, returns the distance raster
and caches the tree for `Grid.path_to(end)`. Paths are returned as (n, 2) arrays of (row, col).

## Douglas Peucker
As we need Douglas Peucker to remove the oscillating behavior in a post-processing step, we export it as well (`cfsrouting.douglas_peucker`). DP can be run with a mask, in which case we simplify within the homotopy class and never cross an obstacle, or without one, in which case unconstrained simplification is performed.

## Penalty Algorithm
A simple algorithm to find alternative paths is to iteratively compute shortest paths and penalize the shortest path (maybe extend each edge by multiplying with 1.1). This leads to "shortest" paths sweeping across the plane preferring non-penalized edges finally jumping into new homotopy groups. However, the downside is that the amount of penalty is high near the search start which we remedy with homotopy-constrained Douglas Peucker.

Other algorithms to find alternative paths do exist, but are not part of this collection for now.

The penalty algorithm modifies the weightmap and the modified weightmap is an interesting asset in itself as it will have a very high weight for edges crossing narrow passages. This is exported as a raster using the mean of all out-edges of each vertex (`Grid.mean_weights`, `bottleneck_map`). Start and end cells lie on every route and dominate the raw values.

## Approximate Homotopy Predicate
We compute whether two shortest paths are homotopic approximately by checking whether the scanline-filled polygon spanned by them is empty (`same_homotopy`). This is exact for paths that do not cross each other (see the counter-example above). For 3D alternative paths, a different definition would have to be used.

## Approximate Shortest Homotopic Path

`string_pull` greedily replaces sub-paths by straight segments as long as the segment touches no blocked cell and the region between segment and sub-path is empty. `random_prune` is the original randomized variant, pruning random triangles if they are empty. Neither is exact (exact algorithms for shortest paths in a homotopy class exist, but expect a triangulated space representation), but both give a good estimate of the distance to be traveled.
