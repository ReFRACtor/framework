# The names refractor.framework and its subpackages have.
# Origin: plan F1 step 14 (DR34), after geocal's init_test.py
import importlib
import shutil
import subprocess
import sys
import types
from pathlib import Path

import pytest
import refractor.framework as rf

top = Path(__file__).parents[2]
package = Path(rf.__file__).parent

# What the package doesn't import by itself (__private__ in its __init__.py)
private = {"config", "executor", "factory", "heritage", "programs", "version_util"}
subpackages = ["config", "director", "executor", "factory", "factory.creator", "heritage.output", "input"]


def modules(directory):
    return sorted(p.stem for p in directory.glob("*.py") if p.stem != "__init__")


def run(code):
    r = subprocess.run([sys.executable, "-c", code], check=False, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout.split()


@pytest.mark.skipif(shutil.which("mkinit") is None or shutil.which("ruff") is None,
                    reason="need mkinit and ruff")
def test_up_to_date():
    '''Otherwise run script/update_init.sh'''
    r = subprocess.run([top / "script/update_init.sh", "--check"], check=False, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr


def test_every_module_is_imported():
    loaded = run("import sys, refractor.framework\nprint(*sys.modules)")
    assert [m for m in modules(package)
            if m not in private and f"refractor.framework.{m}" not in loaded] == []


@pytest.mark.parametrize("name", [None, *subpackages])
def test_every_name_is_exported(name):
    '''Each module's __all__ is there, as the module's own object'''
    if name == "heritage.output":
        pytest.importorskip("netCDF4")
    pkg = rf if name is None else importlib.import_module(f"refractor.framework.{name}")
    mods = modules(Path(pkg.__file__).parent)
    if name is None:
        mods = [m for m in mods if m not in private] + ["director", "input"]
    for m in mods:
        mod = importlib.import_module(f"{pkg.__name__}.{m}")
        # The two subpackages have no __all__
        names = getattr(mod, "__all__", None)
        if names is None:
            names = [n for m2 in modules(Path(mod.__file__).parent)
                     for n in importlib.import_module(f"{mod.__name__}.{m2}").__all__]
        for n in names:
            # The creator of the same name replaces it, param.ArrayWithUnit is there
            if (name, m, n) != ("factory", "param", "ArrayWithUnit"):
                assert getattr(pkg, n) is getattr(mod, n), f"{m}.{n}"


@pytest.mark.parametrize("name", [None, *subpackages])
def test_no_stray_module(name):
    '''A star import gives no module but the package's own'''
    if name == "heritage.output":
        pytest.importorskip("netCDF4")
    pkg = "refractor.framework" + ("" if name is None else "." + name)
    space = {}
    exec(f"from {pkg} import *", space)  # noqa: S102
    stray = [n for n, v in space.items() if isinstance(v, types.ModuleType)
             and not v.__name__.startswith(pkg + ".") and n != "__builtins__"]
    if name == "factory":
        # The creators' packages, which "from .creator import *" brings
        stray = [n for n in stray if not space[n].__name__.startswith(pkg)]
    assert stray == []


def test_nothing_heavy_is_imported():
    loaded = run("import sys, refractor.framework\nprint(*sys.modules)")
    assert [m for m in ("matplotlib", "netCDF4", "scipy", "h5py", "refractor.framework.factory",
                        "refractor.framework.heritage") if m in loaded] == []


@pytest.mark.parametrize("name", ["creator", "param", "process_config", "refractor_config", "strategy_list",
                                  "load_config_module", "find_config_function", "np", "os", "version_util"])
def test_names_that_left(name):
    '''Reached through their subpackage'''
    assert run(f"import refractor.framework as rf\nprint(hasattr(rf, {name!r}))") == ["False"]


def test_names_of_the_subpackages():
    from refractor.framework import config, executor, factory
    assert callable(factory.process_config)
    assert factory.param.ArrayWithUnit is not factory.creator.value.ArrayWithUnit
    assert callable(config.refractor_config) and callable(config.strategy_list)
    assert callable(executor.load_config_module) and callable(executor.find_config_function)


def test_a_module_alone():
    '''Each module can be the first one imported'''
    pytest.importorskip("netCDF4")
    for p in sorted(package.rglob("*.py")):
        rel = p.relative_to(package)
        if p.stem == "__init__" or "programs" in rel.parts or "data" in rel.parts:
            continue
        run("import refractor.framework." + ".".join(rel.with_suffix("").parts))
