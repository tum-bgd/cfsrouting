"""Cellular free space routing on raster maps.

The compiled core lives in ``cfsrouting._core``. Its functions are re-exported
here, so ``import cfsrouting as cfs; cfs.graphFromBitmap(...)`` keeps working.
Higher-level tools are in the submodules:

- ``cfsrouting.homotopy``: approximate homotopy test, ``HomotopyLibrary``
- ``cfsrouting.alternatives``: ``penalty_alternatives``, ``bottleneck_map`` (raw, one pair)
- ``cfsrouting.bottleneck``: ``homotopy_bottleneck`` (normalised, sampled pairs, null model)
- ``cfsrouting.persistence``: ``persistent_alternatives`` for continuous cost rasters (DEM)
- ``cfsrouting.simplify``: ``string_pull``, ``douglas_peucker``, ``path_length``
- ``cfsrouting.geo``: ``GeoGrid`` for GeoTIFFs and world coordinates (needs the ``geo`` extra)
"""
from ._core import Grid, dijkstra, empty, fill, freeGraph, getpath, getweights, graphFromBitmap
from .alternatives import Alternative, AlternativesResult, bottleneck_map, penalty_alternatives
from .bottleneck import BottleneckResult, homotopy_bottleneck, sample_pairs
from .homotopy import HomotopyLibrary, mask_from_cost, same_homotopy
from .persistence import PersistentAlternative, PersistentAlternativesResult, persistent_alternatives
from .simplify import douglas_peucker, path_length, string_pull

try:
    from importlib.metadata import PackageNotFoundError, version

    __version__ = version("cfsrouting")
except PackageNotFoundError:  # running from a source tree without installing
    __version__ = "0+unknown"

__all__ = [
    "Alternative",
    "AlternativesResult",
    "BottleneckResult",
    "Grid",
    "HomotopyLibrary",
    "bottleneck_map",
    "dijkstra",
    "douglas_peucker",
    "empty",
    "fill",
    "freeGraph",
    "getpath",
    "getweights",
    "graphFromBitmap",
    "homotopy_bottleneck",
    "mask_from_cost",
    "path_length",
    "penalty_alternatives",
    "persistent_alternatives",
    "PersistentAlternative",
    "PersistentAlternativesResult",
    "sample_pairs",
    "same_homotopy",
    "string_pull",
]
