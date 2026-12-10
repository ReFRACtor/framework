# Origin: F0 step 3 (C++23 and boost::regex to std::regex). Compiled modules
# used next to refractor.framework must work whichever is imported first: two
# extension modules that export the same C++ symbols (a Boost, a standard
# library ABI) can bind each other's code, and the failure then depends on the
# import order. Each case runs in its own interpreter, imports one module
# before and one after refractor.framework, and calls into both.
import subprocess
import sys
import textwrap

import pytest

# The compiled modules refractor-muses' environment had next to framework
# (2026-11-12); onnxruntime and py_retrieve's pyoss are tested where present.
MODULES = {
    "numpy": "assert numpy.arange(4).sum() == 6",
    "scipy": "import scipy.linalg; assert abs(scipy.linalg.det(numpy.eye(3)) - 1) < 1e-12",
    "h5py": "f = h5py.File('m', 'w', driver='core', backing_store=False); "
            "f['a'] = numpy.arange(3); assert f['a'][2] == 2; f.close()",
    "netCDF4": "d = netCDF4.Dataset('m.nc', 'w', diskless=True); d.createDimension('x', 2); d.close()",
    "onnxruntime": "assert onnxruntime.get_device()",
    "py_retrieve.pyoss": "assert py_retrieve.pyoss is not None",
}

RF_CALL = """
import refractor.framework as rf
import numpy
assert abs(rf.DoubleWithUnit(1.0, "m").convert(rf.Unit("cm")).value - 100) < 1e-12
assert rf.ArrayWithUnit_double_1(numpy.array([1.0, 2.0]), "m").value[1] == 2.0
"""


def importable(name):
    r = subprocess.run([sys.executable, "-c", f"import {name}"], capture_output=True,
                       check=False)
    return r.returncode == 0


@pytest.mark.parametrize("first", ["module", "framework"])
@pytest.mark.parametrize("module", sorted(MODULES))
def test_import_order(module, first):
    if not importable(module):
        pytest.skip(f"{module} is not in this environment")
    mod_part = f"import numpy\nimport {module}\n{MODULES[module]}\n"
    code = mod_part + RF_CALL if first == "module" else RF_CALL + mod_part
    # The calls run again after both imports, whichever came first
    code += MODULES[module] + "\n" + RF_CALL
    r = subprocess.run([sys.executable, "-c", textwrap.dedent(code)],
                       capture_output=True, text=True, timeout=300, check=False)
    assert r.returncode == 0, r.stderr[-2000:]
