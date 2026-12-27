# Tests of the refractor.framework.heritage subpackage as a whole; its
# modules have their own heritage_<module>_test.py.
import subprocess
import sys

import pytest


# Origin: F1 step 2c: heritage code is imported by name, never with the package
def test_not_imported_with_the_package():
    pytest.importorskip("netCDF4")
    code = ("import sys\n"
            "import refractor.framework as rf\n"
            "assert not [m for m in sys.modules if m.startswith('refractor.framework.heritage')]\n"
            "assert not hasattr(rf, 'StrategyExecutor')\n"
            "from refractor.framework import heritage\n"
            "print(all(hasattr(heritage, n) for n in heritage.__all__))\n")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert r.stdout.strip() == "True"
