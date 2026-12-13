"""Build configuration for the C++ extension. Package metadata lives in pyproject.toml."""
from glob import glob

from pybind11.setup_helpers import Pybind11Extension, build_ext
from setuptools import setup

ext_modules = [
    Pybind11Extension(
        "cfsrouting._core",
        sorted(glob("src/*.cpp")),
        include_dirs=["src"],
        cxx_std=17,
    ),
]

setup(ext_modules=ext_modules, cmdclass={"build_ext": build_ext})
