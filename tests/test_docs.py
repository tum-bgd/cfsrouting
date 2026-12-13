"""Every public name must be documented in docs/guide.md."""
from pathlib import Path

import pytest

import cfsrouting as cfs
from cfsrouting import geo, simplify

GUIDE = (Path(__file__).resolve().parents[1] / "docs" / "guide.md").read_text()

GRID_MEMBERS = [n for n in dir(cfs.Grid) if not n.startswith("_")]
SIMPLIFY_PUBLIC = [n for n in dir(simplify) if not n.startswith("_") and callable(getattr(simplify, n))
                   and getattr(getattr(simplify, n), "__module__", "") == simplify.__name__]
GEO_PUBLIC = [n for n in dir(geo) if not n.startswith("_") and callable(getattr(geo, n))
              and getattr(getattr(geo, n), "__module__", "") == geo.__name__]
GEOGRID_MEMBERS = [n for n in vars(geo.GeoGrid) if not n.startswith("_")]


@pytest.mark.parametrize("name", sorted(set(cfs.__all__) | set(SIMPLIFY_PUBLIC) | set(GEO_PUBLIC)))
def test_public_function_documented(name):
    assert f"`{name}" in GUIDE or f"{name}(" in GUIDE, f"{name} missing from docs/guide.md"


@pytest.mark.parametrize("name", GRID_MEMBERS)
def test_grid_member_documented(name):
    assert name in GUIDE, f"Grid.{name} missing from docs/guide.md"


@pytest.mark.parametrize("name", GEOGRID_MEMBERS)
def test_geogrid_member_documented(name):
    assert name in GUIDE, f"GeoGrid.{name} missing from docs/guide.md"


@pytest.mark.parametrize("name", sorted(set(cfs.__all__) | set(GRID_MEMBERS)))
def test_public_function_has_docstring(name):
    obj = getattr(cfs, name, None) or getattr(cfs.Grid, name)
    doc = (getattr(obj, "__doc__", None) or "").strip()
    if isinstance(obj, property) or type(obj).__name__ == "property":
        return
    # pybind11 puts the signature on the first line; require text after it
    lines = [l for l in doc.splitlines() if l.strip()]
    assert len(lines) >= 2 or (lines and "(" not in lines[0].split(" ")[0]), f"{name} has no docstring"
