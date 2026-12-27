# The program create_solar_tables, run as a user runs it.
# Origin: plan F1 step 12b
import os
import subprocess
import sysconfig

import numpy as np
import pytest

pytest.importorskip("netCDF4")

import refractor.framework as rf
from pytest import approx
from refractor.framework.input import paths
from refractor.framework.programs.create_solar_tables import (
    band_grid,
    create_solar_tables,
)

program = os.path.join(sysconfig.get_path("scripts"), "create_solar_tables")
solar_model = os.path.join(os.path.dirname(__file__), "../../input/common/input/l2_solar_model.h5")

# In l2_solar_model.h5's bands 1 and 2, in nm for the first run
bands = [(13140.0, 13150.0), (6200.0, 6210.0)]


@pytest.fixture(scope="module")
def tables(tmp_path_factory):
    fname = tmp_path_factory.mktemp("solar") / "solar.h5"
    args = []
    for band in bands:
        args += ["--band", *(repr(1e7 / v) for v in band)]
    r = subprocess.run([program, *args, "--unit", "nm", "--padding", "50", "--spacing", "0.01",
                        "-o", str(fname)], check=False, capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, r.stderr
    return rf.HdfFile(str(fname))


@pytest.mark.parametrize("i", [1, 2])
def test_absorption(tables, i):
    ours = rf.SolarAbsorptionTable(tables, f"Solar/Absorption/Absorption_{i}")
    # On the table's own points, so nothing is interpolated
    grid = rf.SpectralDomain(tables.read_double_1d(f"Solar/Absorption/Absorption_{i}/wavenumber")[1000:-1000])
    line_list = rf.SolarAbsorptionGfitFile(paths.solar_line_list_filename, 1.0)
    a = ours.solar_absorption_spectrum(grid).value
    assert a.min() < 0.99
    assert a == approx(line_list.solar_absorption_spectrum(grid).value, abs=1e-6)
    # The model the example configurations use has the same lines. It was made
    # from another version of the line list (solar_merged_20160127.108, by its
    # attributes), so the depth of some differs by up to 0.04.
    model = rf.SolarAbsorptionTable(rf.HdfFile(solar_model), f"Solar/Absorption/Absorption_{i}")
    m = model.solar_absorption_spectrum(grid).value
    assert a == approx(m, abs=0.05)
    assert np.corrcoef(a, m)[0, 1] > 0.98


@pytest.mark.parametrize("i", [1, 2])
def test_continuum(tables, i):
    low, high = bands[i - 1]
    grid = rf.SpectralDomain(np.linspace(low, high, 5))
    ours = rf.SolarContinuumTable(tables, f"Solar/Continuum/Continuum_{i}", False)
    model = rf.SolarContinuumTable(rf.HdfFile(solar_model), f"Solar/Continuum/Continuum_{i}", False)
    c = ours.solar_continuum_spectrum(grid).spectral_range
    m = model.solar_continuum_spectrum(grid).spectral_range
    assert c.units == m.units
    # SOLSPEC has the lines in it
    ratio = c.data / m.data
    assert np.all(ratio > 0.95) and np.all(ratio < 1.0)


def test_continuum_param(tmp_path):
    fname = tmp_path / "param.h5"
    create_solar_tables(str(fname), bands[:1], padding=50, continuum="param", with_absorption=False)
    grid = rf.SpectralDomain(np.linspace(*bands[0], 5))
    f = rf.HdfFile(str(fname))
    assert not f.has_object("Solar/Absorption")
    c = rf.SolarContinuumTable(f, "Solar/Continuum/Continuum_1", False)
    m = rf.SolarContinuumTable(rf.HdfFile(solar_model), "Solar/Continuum/Continuum_1", False)
    assert c.solar_continuum_spectrum(grid).value == approx(m.solar_continuum_spectrum(grid).value, rel=0.02)


def test_band_grid():
    g = band_grid((101.0, 100.0), 1.0, 0.25)
    assert g[0] == 99.0 and g[-1] == approx(102.0) and len(g) == 13
    with pytest.raises(ValueError, match="goes down to"):
        band_grid((100.0, 101.0), 150.0, 0.1)


@pytest.mark.parametrize("kwargs, message", [
    ({"spacing": 0.0}, "spacing"),
    ({"continuum": "planck"}, "planck"),
    # Beyond the 2397 nm the measurement goes to
    ({"bands": [(3000.0, 3010.0)], "with_absorption": False}, "not enough"),
])
def test_refused(tmp_path, kwargs, message):
    '''No file is left behind'''
    fname = tmp_path / "x.h5"
    with pytest.raises(ValueError, match=message):
        create_solar_tables(str(fname), **{"bands": bands, "padding": 10.0, **kwargs})
    assert not fname.exists()
