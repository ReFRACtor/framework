"""Make some python packages unimportable, to check that framework's package
imports, and its tests pass or skip, without them.

Put this directory first on PYTHONPATH and python imports this file when it
starts (the site module imports "sitecustomize"). script/check_all.sh runs
the python tests this way.

BLOCKED are what "import refractor.framework" must not need (matplotlib,
netCDF4, scipy; the subpackages that write netCDF files do need netCDF4) and
what only the tests, or jsonpickle's one use in swig_shelve.py, want. An import
of a blocked package raises ModuleNotFoundError, and importlib.util.find_spec
gives None for it. (From geocal's file of the same name.)
"""

import importlib.util
import sys

BLOCKED = ("matplotlib", "netCDF4", "scipy", "h5py", "jsonpickle")


def _blocked(name):
    return name.partition(".")[0] in BLOCKED


_find_spec = importlib.util.find_spec


def _find_spec_blocked(name, package=None):
    full = importlib.util.resolve_name(name, package) if name.startswith(".") else name
    return None if _blocked(full) else _find_spec(name, package)


importlib.util.find_spec = _find_spec_blocked


class _Blocker:
    """Meta path finder, first on sys.meta_path, that refuses the blocked packages"""

    def find_spec(self, name, path=None, target=None):
        if _blocked(name):
            raise ModuleNotFoundError(f"No module named {name!r} (blocked by {__file__})", name=name)


sys.meta_path.insert(0, _Blocker())
