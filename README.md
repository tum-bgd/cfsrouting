Cellular Free Space Routing
====================


This Python package provides constrained free space routing on raster maps: shortest paths on masks and cost rasters, alternative routes in distinct homotopy classes, homotopy-preserving simplification, bottleneck maps and georeferenced I/O.

- [User guide and API reference](docs/guide.md)
- [Background and implementation notes](docs/docs.md)
- [Alternative Path Examples with Simplification](docs/simplification.md)

# Install

Binary wheels are built by CI (see the *Wheels* workflow). Building from source only needs a
C++17 compiler; there are no other native dependencies:

```
pip install .            # regular install
pip install -e ".[test]" # development install (same as `make`)
pytest                   # run the tests (same as `make test`)
```

# Quick start

```python
import numpy as np
import cfsrouting as cfs

mask = np.zeros((100, 150), np.uint8)
mask[30:50, 30:80] = 1                       # obstacle (anything != walkable)
grid = cfs.Grid.from_mask(mask, walkable=0)  # or cfs.Grid.from_cost(float_cost_raster)

path = grid.shortest_path((5, 5), (95, 145))  # A*, (n, 2) array of (row, col)
grid.penalise(path, 1.5)                      # penalty method for alternatives
alternative = grid.shortest_path((5, 5), (95, 145))
bottlenecks = grid.mean_weights()             # raster, high where penalties pile up
```

Alternatives in distinct homotopy classes, simplification and georeferenced I/O:

```python
res = cfs.penalty_alternatives(grid, mask, (5, 5), (95, 145), factor=2.0, max_stretch=1.5)
for alt in res.alternatives:                  # sorted by cost, one per homotopy class
    print(alt.cost, alt.stretch)
    polyline = cfs.string_pull(mask, alt.path)  # shortest-ish path in the same class

from cfsrouting.geo import GeoGrid            # pip install "cfsrouting[geo]"
gg = GeoGrid.from_raster("dem_cost.tif")      # float cost raster, nodata = blocked
route = gg.shortest_path((690100, 5335200), (691800, 5336900))   # world coordinates
```

The original handle-based functions (`graphFromBitmap`, `dijkstra`, `getpath`, `getweights`)
still work, so the notebooks run unchanged.

# Play with it
Install the notebook extras and start Jupyter:
```
pip install -e ".[notebooks]"
jupyter notebook
```

# Example (see Simplification.ipynb)

[Alternative routes and simplification](docs/simplification.md): seven ways of crossing a hall with
three obstacles (red: penalty-method routes, blue: string-pulled within the same homotopy class),
and the bottleneck map.

![](docs/simplification_files/simplification_6_0.png)
![](docs/simplification_files/simplification_8_1.png)
