"""Build configuration for the C++ extension. Package metadata lives in pyproject.toml."""
import os
from glob import glob

from pybind11.setup_helpers import Pybind11Extension, build_ext
from setuptools import setup

# Boost Graph is header-only. Set BOOST_ROOT (or BOOST_INCLUDEDIR) if the
# headers are not on the default include path, e.g. on macOS with Homebrew.
include_dirs = ["src"]
for var in ("BOOST_INCLUDEDIR", "BOOST_ROOT"):
    if os.environ.get(var):
        root = os.environ[var]
        include_dirs.append(os.path.join(root, "include") if var == "BOOST_ROOT" else root)
for prefix in ("/opt/homebrew/include", "/usr/local/include"):
    if os.path.isdir(os.path.join(prefix, "boost")):
        include_dirs.append(prefix)

ext_modules = [
    Pybind11Extension(
        "cfsrouting._core",
        sorted(glob("src/*.cpp")),
        include_dirs=include_dirs,
        cxx_std=17,
    ),
]

setup(ext_modules=ext_modules, cmdclass={"build_ext": build_ext})
