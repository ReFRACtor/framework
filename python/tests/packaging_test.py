# The installed distributions: version, licence, requirements, programs.
import os
import re
import sys
from importlib import metadata

import pytest
import refractor.framework as rf

distributions = ["refractor-framework", "refractor-framework-swig"]


# Origin: plan F1 step 12. The number is written in CMakeLists.txt only.
@pytest.mark.parametrize("name", distributions)
def test_version(name):
    assert metadata.version(name) == rf.__version__


@pytest.mark.parametrize("name", distributions)
def test_metadata(name):
    m = metadata.metadata(name)
    assert m["Requires-Python"] == ">=3.13"
    assert m["License-Expression"] == "BSD-3-Clause"


def test_requirements():
    '''What the package imports, and nothing only a build or a test needs'''
    req = [r for r in metadata.requires("refractor-framework") if "extra ==" not in r]
    assert sorted(req) == ["jsonpickle", "netcdf4", "numpy"]
    assert metadata.requires("refractor-framework-swig") == \
        [f"refractor-framework=={rf.__version__}"]


# Origin: plan F1 step 12 (geocal's install and wheel had no licence).
@pytest.mark.parametrize("name", distributions)
def test_license_in_distribution(name):
    found = [f for f in metadata.files(name) if f.name == "LICENSE.txt"]
    assert found
    assert "California Institute of Technology" in found[0].read_text()


def test_license_in_prefix():
    fname = os.path.join(sys.prefix, "share/licenses/refractor-framework/LICENSE.txt")
    with open(fname) as fh:
        assert "California Institute of Technology" in fh.read()


# Origin: plan F1 step 12, the review of F1 (LIDORT's statement was missing)
@pytest.mark.parametrize("statement, code", [
    ("LIDORT_3.8.3_License_statement.txt", "LIDORT_3p8p3 is free software"),
    ("VLIDORT_2.8.3_License_statement.txt", "VLIDORT_2p8p3 is free software"),
    ("FO_1.5.3_License_statement.txt", "FO CODE is free software"),
    ("GNU_General_3p0.txt", "GNU GENERAL PUBLIC LICENSE"),
])
def test_rt_licenses_in_prefix(statement, code):
    top = os.path.join(sys.prefix, "share/licenses/refractor-framework/thirdparty")
    if not os.path.isdir(top):
        pytest.skip("the RT codes come from their own packages in this build")
    with open(os.path.join(top, statement)) as fh:
        assert code in fh.read()


def test_entry_points():
    '''Each program's function can be imported'''
    pytest.importorskip("netCDF4")
    ep = [e for e in metadata.distribution("refractor-framework").entry_points
          if e.group == "console_scripts"]
    assert "run_rf_config" in [e.name for e in ep]
    for e in ep:
        assert callable(e.load())


@pytest.mark.skipif(sys.platform != "linux", reason="needs /proc")
def test_library_soname():
    '''The bindings load the library by its major version'''
    major = rf.__version__.split(".")[0]
    with open("/proc/self/maps") as fh:
        loaded = set(re.findall(r"\S+/librefractor\.so\S*", fh.read()))
    assert loaded and all(f"librefractor.so.{major}" in f for f in loaded)
