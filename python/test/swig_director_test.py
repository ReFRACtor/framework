# Python subclasses of the C++ classes, and what the wrappers export.
import numpy as np
import pytest
from refractor import framework as rf
from test_support import *
from test_support.creator_support import example_config
from refractor.framework.factory import process_config


# The generated module lists what `import *` exports in %python_export;
# named_spectrum.i listed "ObserverNamedSpectrum" twice and not the vector
# observer (a strict xfail until fixed).
# Origin: plan FT3(e), DR10, F0 step 9, bug 105
def test_vector_observer_exported():
    assert hasattr(rf, "ObserverNamedSpectrumVector")


# What the overrides record, and the names of the overrides that raise
CALLS = []


RAISE = set()


class Boom(Exception):
    pass


def hit(name):
    """Called first in each override: record it, raise Boom if asked to"""
    CALLS.append(name)
    if name in RAISE:
        raise Boom(name)


class PyVmr(rf.AbsorberVmrImpBase):
    def __init__(self, base, press):
        super().__init__()
        self.base = base
        self.init("CO2", np.array([1e-6]), press)

    def volume_mixing_ratio(self, p):
        hit("volume_mixing_ratio")
        return self.base.volume_mixing_ratio(p)

    def calc_vmr(self):
        hit("calc_vmr")

    def clone(self):
        return PyVmr(self.base, self.mapped_pressure)

    def _v_sub_state_identifier(self):
        return "pyvmr"

    def state_vector_name_i(self, i):
        return "pyvmr 0"


# Origin: F0 step 9a, bug 107. AbsorberVmrImpBase.i didn't declare
# vmr_grid, so C++ (AbsorberXSec) calling it on a Python subclass ended in
# RecursionError (the AbsorberVmrImpBase scenario was a strict xfail). Now
# the base's vmr_grid works through the director, and an override of it is
# the one C++ calls.
@require_serialize
def test_absorber_vmr_imp_base_vmr_grid_override(lambertian_objects):
    c = lambertian_objects

    class PyVmrGrid(PyVmr):
        def vmr_grid(self, p, gtype=rf.Pressure.INCREASING_PRESSURE):
            hit("vmr_grid")
            return self.base.vmr_grid(p, gtype)

    plain = PyVmr(rf.AbsorberVmrLevel(c.pressure, np.full(c.pressure.number_level, 1e-6), "CO2"), c.pressure)
    assert plain.vmr_grid(c.pressure).value == pytest.approx(np.full(c.pressure.number_level, 1e-6))
    v = PyVmrGrid(rf.AbsorberVmrLevel(c.pressure, np.full(c.pressure.number_level, 1e-6), "CO2"), c.pressure)
    table = rf.XSecTableSimple(rf.ArrayWithUnit_double_1(np.array([1.0, 2.0]), "cm^-1"), rf.ArrayWithUnit_double_2(np.ones((2, 2)), "cm^2"), 1.0)
    ab = rf.AbsorberXSec([v], c.pressure, c.temperature, [c.atmosphere.altitude_obj[0]], [table])
    CALLS.clear()
    od = ab.optical_depth_each_layer(1.5, 0)
    assert "vmr_grid" in CALLS
    assert np.all(np.isfinite(od.value))


# Origin: plan FT3(e), DR10, bug 108. ils_grating.i declared a constructor
# with a plain number for the half width that ils_grating.h does not have:
# SWIG converted the number to a DoubleWithUnit without a unit and apply_ils
# then failed converting it to cm^-1 (a strict xfail until F0 step 9a). The
# constructor is gone: a plain number is refused, a half width with a unit
# works.
def test_ils_grating_half_width_as_number():
    disp = rf.DispersionPolynomial(np.array([12869.5614, 0.199492886]), rf.Unit("cm^-1"),
                                   np.arange(1.0, 1806.0), "A-Band")
    table = rf.IlsTableLinear(rf.HdfFile(unit_test_data + "in/ils/ils_linear_table.h5"), 0, "A-Band", "o2")
    with pytest.raises(TypeError):
        rf.IlsGrating(disp, table, 20.0)
    ils = rf.IlsGrating(disp, table, rf.DoubleWithUnit(20.0, "cm^-1"))
    r = ils.apply_ils(np.linspace(12800.0, 12960.0, 800), np.ones(800), [10, 11, 12])
    assert r.shape == (3,)


# A Python override that returns something that isn't an array of the right
# rank, called from C++ (NLLSProblem::cost calls residual()): the directorout
# typemap set the TypeError but went on with a null numpy object, a crash.
# Now the TypeError comes back to the caller, and the next call works.
# Origin: plan F0 step 10, bug 180
@pytest.mark.parametrize("bad", ["not an array", np.zeros((5, 1)), np.array(1.0)], ids=["str", "rank2", "rank0"])
def test_override_returning_a_bad_array_is_a_type_error(bad):
    class PyResidual(rf.NLLSMaxAPosteriori):
        result = bad

        def _v_residual(self):
            return self.result

    config = process_config(example_config("lambertian"))
    nlls = PyResidual(config.retrieval.solver.problem.max_a_posteriori)
    with pytest.raises(TypeError, match="expecting type  Array<double,1>"):
        nlls.cost  # noqa: B018 (the property calls residual() from C++)
    nlls.result = np.ones(5)
    assert nlls.cost == pytest.approx(2.5)
