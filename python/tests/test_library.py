"""The library, the package and the guide agree."""

import re
from pathlib import Path

import pytest

import rdb
from rdb import _ffi

REPO = Path(__file__).parents[2]


def test_abi_version_is_the_same_everywhere():
    header = (REPO / "include" / "rdb_ocean.h").read_text()
    version = re.search(r"#define RDB_OCEAN_ABI_VERSION (\d+)", header)
    assert int(version[1]) == _ffi.ABI_VERSION
    assert rdb.get_lib().rdb_ocean_abi_version() == _ffi.ABI_VERSION


def test_a_library_of_another_version_is_refused():
    class Old:
        def __getattr__(self, name):
            raise AttributeError(name)

    class Newer:
        def rdb_ocean_abi_version(self):
            return _ffi.ABI_VERSION + 1

    for lib in (Old(), Newer()):
        with pytest.raises(rdb.LibraryVersionError, match="Rebuild"):
            _ffi._check_abi(lib, "librdb_core.so")


def test_package_version_is_the_project_version():
    cmake = (REPO / "CMakeLists.txt").read_text()
    assert re.search(r"VERSION (\S+)\n", cmake.split("project(")[1])[1] == (
        rdb.__version__)


def test_every_declared_function_is_in_the_header():
    header = (REPO / "include" / "rdb_ocean.h").read_text()
    declared = set(re.findall(r"lib\.(rdb_\w+)\.argtypes",
                              Path(_ffi.__file__).read_text()))
    assert not [name for name in declared if f"{name}(" not in header]


def test_the_guide_names_every_object():
    import importlib
    import inspect
    guide = (REPO / "rdb_docs/source/python_interface.rst").read_text()
    missing = []
    for mod in ("barotropic", "biogeochemistry", "boundaries", "buoyancy",
                "cavity", "closures", "coriolis", "diagnostics", "forcing",
                "grids", "ice", "pressure", "tracers", "vcoord"):
        module = importlib.import_module(f"rdb.{mod}")
        for name, cls in inspect.getmembers(module, inspect.isclass):
            if (cls.__module__ == module.__name__
                    and not name.startswith("_") and f"``{name}``" not in guide):
                missing.append(f"{mod}.{name}")
    assert not missing
