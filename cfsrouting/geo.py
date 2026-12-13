"""Georeferenced routing: rasters with an affine transform and CRS, world coordinates in
and out. Reading and writing files needs ``rasterio``; vector output needs ``shapely``
(install with ``pip install cfsrouting[geo]``)."""
from __future__ import annotations

from typing import Callable, Optional, Sequence, Tuple

import numpy as np

from ._core import Grid
from .alternatives import AlternativesResult, penalty_alternatives
from .homotopy import mask_from_cost


def _transform_coeffs(transform) -> Tuple[float, float, float, float, float, float]:
    """(a, b, c, d, e, f) of an affine map x = a*col + b*row + c, y = d*col + e*row + f.
    Accepts an ``affine.Affine`` (as used by rasterio) or a 6-sequence in that order."""
    if hasattr(transform, "a"):
        return (transform.a, transform.b, transform.c, transform.d, transform.e, transform.f)
    a, b, c, d, e, f = (float(v) for v in tuple(transform)[:6])
    return a, b, c, d, e, f


class GeoGrid:
    """A ``Grid`` plus the raster's affine transform and CRS."""

    def __init__(self, grid: Grid, mask: np.ndarray, transform, crs=None):
        self.grid = grid
        self.mask = np.ascontiguousarray(mask, dtype=np.uint8)  # 1 = blocked
        self.transform = transform
        self.crs = crs
        a, b, c, d, e, f = _transform_coeffs(transform)
        self._fwd = np.array([[a, b, c], [d, e, f]], dtype=float)
        det = a * e - b * d
        if det == 0:
            raise ValueError("transform is not invertible")
        self._inv = np.array([[e, -b], [-d, a]], dtype=float) / det

    # ---- construction ----
    @classmethod
    def from_array(cls, array: np.ndarray, transform, crs=None, walkable: Optional[int] = None,
                   cost_fn: Optional[Callable[[np.ndarray], np.ndarray]] = None,
                   neighbourhood: int = 8, corner_cutting: bool = False) -> "GeoGrid":
        """Build from an array. With ``walkable``, cells equal to it are free (mask mode);
        otherwise the array (or ``cost_fn(array)``) is used as a cost raster."""
        if walkable is not None:
            mask_in = np.ascontiguousarray(array, dtype=np.uint8)
            grid = Grid.from_mask(mask_in, walkable, neighbourhood, corner_cutting)
            mask = (mask_in != walkable).astype(np.uint8)
        else:
            cost = np.asarray(cost_fn(array) if cost_fn else array, dtype=float)
            grid = Grid.from_cost(cost, neighbourhood, corner_cutting)
            mask = mask_from_cost(cost)
        return cls(grid, mask, transform, crs)

    @classmethod
    def from_raster(cls, path, band: int = 1, **kwargs) -> "GeoGrid":
        """Read a GeoTIFF (or any GDAL raster) with rasterio. Nodata becomes blocked in cost mode."""
        import rasterio

        with rasterio.open(path) as ds:
            arr = ds.read(band, masked=True)
            transform, crs = ds.transform, ds.crs
        if kwargs.get("walkable") is None:
            arr = arr.astype(float).filled(np.inf)  # cost mode: nodata is blocked
        else:
            # mask mode: fill nodata with any value other than `walkable` so it is blocked
            arr = arr.filled(255 if kwargs["walkable"] != 255 else 254)
        return cls.from_array(np.asarray(arr), transform, crs, **kwargs)

    # ---- coordinates ----
    def to_world(self, cells) -> np.ndarray:
        """(n, 2) (row, col) cells to (n, 2) (x, y) world coordinates of the cell centres."""
        rc = np.asarray(cells, dtype=float).reshape(-1, 2)
        cols, rows = rc[:, 1] + 0.5, rc[:, 0] + 0.5
        return (self._fwd @ np.vstack([cols, rows, np.ones(len(rc))])).T

    def to_cell(self, xy) -> np.ndarray:
        """(n, 2) (x, y) world coordinates to (n, 2) integer (row, col) cells."""
        p = np.asarray(xy, dtype=float).reshape(-1, 2)
        colrow = (self._inv @ (p - self._fwd[:, 2]).T).T
        return np.floor(colrow[:, ::-1]).astype(np.int64)

    def _cell(self, xy) -> Tuple[int, int]:
        r, c = self.to_cell(xy)[0]
        return int(r), int(c)

    # ---- routing ----
    def shortest_path(self, start_xy: Sequence[float], end_xy: Sequence[float]) -> np.ndarray:
        """Shortest path between world points, as (n, 2) world coordinates."""
        cells = self.grid.shortest_path(self._cell(start_xy), self._cell(end_xy))
        return self.to_world(cells) if len(cells) else np.empty((0, 2))

    def alternatives(self, start_xy, end_xy, **kwargs) -> AlternativesResult:
        """``penalty_alternatives`` between world points; paths stay in (row, col) cells."""
        return penalty_alternatives(self.grid, self.mask, self._cell(start_xy), self._cell(end_xy), **kwargs)

    # ---- output ----
    def to_linestring(self, cells):
        """shapely LineString in world coordinates for a (row, col) path."""
        from shapely.geometry import LineString

        return LineString(self.to_world(cells))

    def to_geojson(self, paths, properties: Optional[Sequence[dict]] = None) -> dict:
        """GeoJSON FeatureCollection (dict) of (row, col) paths in the raster CRS."""
        features = []
        for k, cells in enumerate(paths):
            props = dict(properties[k]) if properties else {"id": k}
            features.append({
                "type": "Feature",
                "properties": props,
                "geometry": {"type": "LineString", "coordinates": self.to_world(cells).tolist()},
            })
        fc = {"type": "FeatureCollection", "features": features}
        # Coordinates are in the raster CRS. RFC 7946 GeoJSON assumes WGS84 and has no "crs"
        # member; we add the legacy member so GIS tools can pick up the CRS.
        if self.crs is not None:
            fc["crs"] = {"type": "name", "properties": {"name": str(self.crs)}}
        return fc

    def write_raster(self, path, array: np.ndarray, nodata: Optional[float] = None) -> None:
        """Write a float raster (e.g. a bottleneck map) with this grid's georeference."""
        import rasterio

        arr = np.asarray(array, dtype=np.float32)
        with rasterio.open(path, "w", driver="GTiff", height=arr.shape[0], width=arr.shape[1], count=1,
                           dtype="float32", crs=self.crs, transform=self.transform, nodata=nodata) as dst:
            dst.write(arr, 1)


def rasterize(geometries, shape: Tuple[int, int], transform, value: int = 1, all_touched: bool = True) -> np.ndarray:
    """Burn vector geometries (shapely objects or GeoJSON-like dicts) into a uint8 mask,
    e.g. building footprints or walls as obstacles (value 1, background 0)."""
    from rasterio import features

    return features.rasterize(((g, value) for g in geometries), out_shape=shape, transform=transform,
                              fill=0, all_touched=all_touched, dtype="uint8")
