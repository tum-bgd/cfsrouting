"""Cellular free space routing on raster maps.

The compiled core lives in ``cfsrouting._core``; its functions are re-exported
here so that ``import cfsrouting as cfs; cfs.graphFromBitmap(...)`` keeps working.
"""
from ._core import dijkstra, empty, fill, getpath, getweights, graphFromBitmap

__version__ = "0.2.0"

__all__ = ["dijkstra", "empty", "fill", "getpath", "getweights", "graphFromBitmap"]
