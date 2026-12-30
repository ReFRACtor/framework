# Tests of every director class that keeps its trampoline (plan FT3(e), DR10).
#
# The list of director classes comes from the %feature("director") lines of
# the .i files (test_support/swig_director_table.py), so it can't go stale.
# The committed table COVERAGE there says, for each class that keeps a
# trampoline under DR10, which scenario below covers it or why it has none.
#
# A scenario is a Python subclass of the director class and something in C++
# that calls its overrides (a solver, a forward model, a state vector, ...).
# For each scenario the generic tests check that
#   * every override it lists is called from C++,
#   * a Python exception raised in an override comes back to the caller as
#     the same exception, and the next call works (no crash),
#   * the object round-trips through pickle (or what happens instead),
#   * C++ keeps the object alive when Python drops its reference, where C++
#     holds a shared_ptr to it.
# This only tests what a Python user sees, so it can be the target of the
# F5 change of wrapper (the trampolines of nanobind).
import gc
import os
import pickle
import re
import sys
import weakref

import numpy as np
import pytest
from refractor import framework as rf
from refractor.framework_swig import named_spectrum as _ns
from test_support import *
from test_support import swig_class_table as sct
from test_support import swig_director_table as sdt
from test_support import swig_smoke_table as sst

UNIT = rf.Unit("W / cm^2 / sr / cm^-1")
# the response of the little linear model of the solver scenarios
A_MAT = np.array([[1.0, 0.5], [0.2, 1.0], [1.0, 1.0], [0.3, 0.7], [0.9, 0.1]])
X_TRUE = np.array([2.0, 3.0])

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


@pytest.fixture(autouse=True)
def _clean():
    CALLS.clear()
    RAISE.clear()
    yield
    RAISE.clear()


def sd5():
    return rf.SpectralDomain(np.linspace(12900.0, 13000.0, 5), rf.Unit("cm^-1"))


# ---------------------------------------------------------------------------
# The Python subclasses. They are at module level so that pickle finds them.
# ---------------------------------------------------------------------------

class PyState(rf.GenericStateImpBase):
    """A two element state, the model of the solver scenarios reads it"""

    def __init__(self, x=(1.0, 1.0)):
        super().__init__()
        self.init(np.array(x, dtype=float), rf.StateMappingLinear())

    def desc(self):
        hit("desc")
        return "PyState"

    def update_sub_state_hook(self):
        hit("update_sub_state_hook")

    def state_vector_name_i(self, i):
        hit("state_vector_name_i")
        return f"PyState element {i}"

    def notify_add(self, sv):
        hit("notify_add")
        super().notify_add(sv)

    def notify_update(self, sv):
        hit("notify_update")
        super().notify_update(sv)

    def update_sub_state(self, sub, cov):
        hit("update_sub_state")
        super().update_sub_state(sub, cov)


class PyMapping(rf.StateMapping):
    """The identity mapping, which records what C++ asks of it"""

    def mapped_state(self, coeff):
        hit("mapped_state")
        return coeff

    def retrieval_state(self, init):
        hit("retrieval_state")
        return init

    def retrieval_size(self, n):
        hit("retrieval_size")
        return n

    def jacobian_retrieval(self, x, jac):
        hit("jacobian_retrieval")
        return jac

    def state_vector_name_index(self, i):
        hit("state_vector_name_index")
        return i


class PyMappedState(rf.GenericStateImpBase):
    def __init__(self, mapping, x=(1.0, 1.0)):
        super().__init__()
        self.init(np.array(x, dtype=float), mapping)


class PyForwardModel(rf.ForwardModel):
    """y = A x, with the Jacobian, x the mapped state of a PyState"""

    def __init__(self, state=None):
        super().__init__()
        self.state = state

    def _v_num_channels(self):
        hit("_v_num_channels")
        return 1

    def spectral_domain(self, i):
        hit("spectral_domain")
        return sd5()

    def radiance(self, i, skip_jacobian=False):
        hit("radiance")
        if self.state is None:
            return rf.Spectrum(sd5(), rf.SpectralRange(A_MAT @ X_TRUE, UNIT))
        x = self.state.mapped_state
        if skip_jacobian or x.jacobian.size == 0:
            return rf.Spectrum(sd5(), rf.SpectralRange(A_MAT @ x.value, UNIT))
        return rf.Spectrum(sd5(), rf.SpectralRange(rf.ArrayAd_double_1(A_MAT @ x.value, A_MAT @ x.jacobian), UNIT))

    def setup_grid(self):
        hit("setup_grid")


class PyObservation(rf.Observation):
    """The data of the solver scenarios: A X_TRUE with an uncertainty"""

    def _v_num_channels(self):
        hit("_v_num_channels")
        return 1

    def spectral_domain(self, i):
        hit("spectral_domain")
        return sd5()

    def radiance(self, i, skip_jacobian=False):
        hit("radiance")
        return rf.Spectrum(sd5(), rf.SpectralRange(A_MAT @ X_TRUE, UNIT, np.full(5, 0.01)))


class PyStacked(rf.StackedRadianceMixin):
    def _v_num_channels(self):
        hit("_v_num_channels")
        return 2

    def spectral_domain(self, i):
        hit("spectral_domain")
        return sd5()

    def radiance(self, i, skip_jacobian=False):
        hit("radiance")
        return rf.Spectrum(sd5(), rf.SpectralRange(np.full(5, i + 1.0), UNIT))


class PyCost(rf.NLLSMaxAPosteriori):
    def __init__(self, mp):
        super().__init__(mp)

    def residual_jacobian(self, *a):
        hit("residual_jacobian")
        return super().residual_jacobian(*a)

    def residual_x(self, x):
        hit("residual_x")
        return super().residual_x(x)

    def jacobian_x(self, x):
        hit("jacobian_x")
        return super().jacobian_x(x)

    def residual_jacobian_x(self, x, r, j):
        hit("residual_jacobian_x")
        return super().residual_jacobian_x(x, r, j)

    def parameters_different(self, x):
        hit("parameters_different")
        return super().parameters_different(x)

    def cost(self):
        hit("cost")
        return super().cost()


class PyObsSolver(rf.ObserverIterativeSolver):
    def notify_update(self, s):
        hit("notify_update")

    def notify_add(self, s):
        hit("notify_add")

    def notify_remove(self, s):
        hit("notify_remove")


class PyObsMap(rf.ObserverMaxAPosterioriSqrtConstraint):
    def notify_update(self, s):
        hit("notify_update")

    def notify_add(self, s):
        hit("notify_add")

    def notify_remove(self, s):
        hit("notify_remove")


class PyObsSv(rf.ObserverStateVector):
    def notify_update(self, s):
        hit("notify_update")

    def notify_add(self, s):
        hit("notify_add")

    def notify_remove(self, s):
        hit("notify_remove")


class PySvObserver(rf.StateVectorObserver):
    """Claims two elements of the state vector and names them"""

    def state_vector_name(self, sv, names):
        hit("state_vector_name")
        super().state_vector_name(sv, names)

    def notify_add(self, sv):
        hit("notify_add")
        super().notify_add(sv)

    def notify_update(self, sv):
        hit("notify_update")

    def notify_remove(self, sv):
        hit("notify_remove")


class PyObsPtrSpectrum(rf.ObserverPtrNamedSpectrum):
    def notify_update(self, s):
        hit("notify_update")
        self.got = getattr(self, "got", []) + [(s.name, s.index, s.spectral_range.data.copy())]

    def notify_add(self, s):
        hit("notify_add")

    def notify_remove(self, s):
        hit("notify_remove")


class PyObsSpectrumVector(_ns.ObserverNamedSpectrumVector):
    def notify_update(self, v):
        hit("notify_update")
        self.got = getattr(self, "got", []) + [[(s.name, s.index, s.spectral_range.data.copy()) for s in v]]

    def notify_add(self, v):
        hit("notify_add")

    def notify_remove(self, v):
        hit("notify_remove")


class PyCacheObserver(rf.CacheInvalidatedObserver):
    def invalidate_cache(self):
        hit("invalidate_cache")



# The cheap model of the forward model scenarios: an instrument of identity
# ILS on an 11 point grid, so a StandardForwardModel run takes microseconds
WN = np.linspace(12900.0, 13000.0, 11)
SD = rf.SpectralDomain(WN, rf.Unit("cm^-1"))
WINDOW = rf.SpectralWindowRange(rf.ArrayWithUnit_double_3(np.array([[[12850.0, 13050.0]]]), "cm^-1"))
_DATA = sst._DATA


class PyRt(rf.RadiativeTransferImpBase):
    """Reflectance of 0.5. SWIG renames reflectance_ptr to reflectance"""

    def __init__(self):
        super().__init__()

    def reflectance(self, sd, i, skip_jacobian=False):
        hit("reflectance")
        return rf.Spectrum(sd, rf.SpectralRange(np.full(sd.data.shape[0], 0.5), rf.Unit("sr^-1")))


class PySpectralWindow(rf.SpectralWindow):
    def _v_number_spectrometer(self):
        hit("_v_number_spectrometer")
        return 1

    def _v_spectral_bound(self):
        hit("_v_spectral_bound")
        return WINDOW.spectral_bound

    def grid_indexes(self, grid, i):
        hit("grid_indexes")
        return WINDOW.grid_indexes(grid, i)


class PySampling(rf.SpectrumSampling):
    def __init__(self):
        super().__init__(1)

    def spectral_domain(self, i, lowres, edge):
        hit("spectral_domain")
        return lowres

    def need_interpolation(self, i):
        hit("need_interpolation")
        return False


class PyEffect(rf.SpectrumEffectImpBase):
    def __init__(self):
        super().__init__(np.array([0.5]), rf.StateMappingLinear())

    def apply_effect(self, spec, grid):
        hit("apply_effect")

    def _v_name(self):
        return "pyeffect"

    def _v_sub_state_identifier(self):
        return "pyeffect"


class PyCorrection(rf.InstrumentCorrection):
    def apply_correction(self, grid, pixels, rad):
        hit("apply_correction")


class PySampleGrid(rf.SampleGridImpBase):
    def __init__(self):
        super().__init__(np.array([0.0]))

    def _v_pixel_grid(self):
        hit("_v_pixel_grid")
        return SD

    def _v_sub_state_identifier(self):
        return "pysamplegrid"

    def state_vector_name_i(self, i):
        return "pysamplegrid 0"


class PyIls(rf.IlsImpBase):
    def __init__(self, grid):
        super().__init__(grid, rf.DoubleWithUnit(0.0, "cm^-1"))

    def apply_ils(self, wn, rad, pixels):
        hit("apply_ils")
        pixels = np.array(pixels)
        if isinstance(rad, rf.ArrayAd_double_1):
            if rad.number_variable:
                return rf.ArrayAd_double_1(rad.value[pixels], rad.jacobian[pixels, :])
            return rf.ArrayAd_double_1(rad.value[pixels])
        return rad[pixels]

    def notify_update(self, grid):
        hit("notify_update")
        super().notify_update(grid)

    def pixel_grid(self):
        hit("pixel_grid")
        return SD


class PyIlsFunction(rf.IlsFunction):
    """A Gaussian. The output argument arrives empty: it has to be resized
    and set by item, a return value is ignored"""

    def ils(self, center, wn, out):
        hit("ils")
        out.resize(len(wn), 0)
        g = np.exp(-0.5 * ((wn - center.value) / 2.0) ** 2)
        for i in range(len(wn)):
            out[i] = rf.AutoDerivativeDouble(float(g[i]))

    def band_name(self):
        hit("band_name")
        return "Test band"


class PyAltitude(rf.Altitude):
    def __init__(self, base):
        super().__init__()
        self.base = base

    def altitude(self, p):
        hit("altitude")
        return self.base.altitude(p)

    def gravity(self, p):
        hit("gravity")
        return self.base.gravity(p)


class PyPressure(rf.PressureImpBase):
    def __init__(self, n=5):
        super().__init__(np.array([1e5]))
        self.n = n

    def calc_pressure_grid(self):
        hit("calc_pressure_grid")

    def pressure_grid(self, gtype=rf.Pressure.INCREASING_PRESSURE):
        hit("pressure_grid")
        return rf.ArrayAdWithUnit_double_1(rf.ArrayAd_double_1(np.linspace(1e3, 1e5, self.n)), "Pa")

    def _v_sub_state_identifier(self):
        return "pypressure"

    def state_vector_name_i(self, i):
        return "pypressure 0"


class PyTemperature(rf.TemperatureImpBase):
    def __init__(self, base, press):
        super().__init__(np.array([0.0]), press)
        self.base = base

    def temperature(self, p):
        hit("temperature")
        return self.base.temperature(p)

    def calc_temperature_grid(self):
        hit("calc_temperature_grid")

    def _v_sub_state_identifier(self):
        return "pytemperature"

    def state_vector_name_i(self, i):
        return "pytemperature 0"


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

    def _v_sub_state_identifier(self):
        return "pyvmr"

    def state_vector_name_i(self, i):
        return "pyvmr 0"


class PyXSecTable(rf.XSecTableImpBase):
    def __init__(self):
        super().__init__(sst.awu1([1.0, 2.0], "cm^-1"), rf.ArrayWithUnit_double_2(np.ones((2, 2)), "cm^2"), 1.0)

    def optical_depth_each_layer_unweighted(self, point, gas, temp):
        hit("optical_depth_each_layer_unweighted")
        return rf.ArrayAdWithUnit_double_1(rf.ArrayAd_double_1(np.full(gas.rows - 1, 1e-3)), "cm^-1")


class PyAbsorber(rf.AbsorberXSec):
    def __init__(self, vmr, press, temp, alt, table):
        super().__init__([vmr], press, temp, [alt], [table])

    def optical_depth_each_layer(self, wn, i):
        hit("optical_depth_each_layer")
        return super().optical_depth_each_layer(wn, i)

    def gas_name(self, i):
        hit("gas_name")
        return super().gas_name(i)


class PyAerosolExtinction(rf.AerosolExtinctionImpBase):
    def __init__(self, press):
        super().__init__("Kahn_2b", np.array([0.1, 0.2]), press)
        self.nlayer = press.number_level - 1

    def calc_aerosol_extinction(self):
        hit("calc_aerosol_extinction")

    def aerosol_extinction(self, gtype=rf.Pressure.INCREASING_PRESSURE):
        hit("aerosol_extinction")
        return rf.ArrayAd_double_1(np.full(self.nlayer, 1e-3))

    def extinction_for_layer(self, i):
        hit("extinction_for_layer")
        return rf.AutoDerivativeDouble(1e-3)

    def _v_model_short_name(self):
        return "pyextinction"

    def _v_sub_state_identifier(self):
        return "pyextinction"

    def state_vector_name_i(self, i):
        return "pyextinction"


class PyAerosolProperty(rf.AerosolPropertyImpBase):
    def __init__(self, nlayer):
        super().__init__(np.array([0.1]))
        self.nlayer = nlayer

    def extinction_coefficient_each_layer(self, wn):
        hit("extinction_coefficient_each_layer")
        return rf.ArrayAd_double_1(np.ones(self.nlayer))

    def scattering_coefficient_each_layer(self, wn):
        hit("scattering_coefficient_each_layer")
        return rf.ArrayAd_double_1(np.full(self.nlayer, 0.9))

    def phase_function_moment_each_layer(self, wn, nmom=-1, nscatt=-1):
        hit("phase_function_moment_each_layer")
        return rf.ArrayAd_double_3(np.ones((self.nlayer, 3, 1)))

    def _v_sub_state_identifier(self):
        return "pyproperty"

    def state_vector_name_i(self, i):
        return "pyproperty"


class PyAbsco(rf.Absco):
    """Wraps a real table, so its answers are real"""

    def __init__(self, base):
        super().__init__()
        self.base = base

    def table_scale(self, wn):
        hit("table_scale")
        return self.base.table_scale(wn)

    def broadener_vmr_grid(self, i):
        hit("broadener_vmr_grid")
        return self.base.broadener_vmr_grid(i)

    def _v_pressure_grid(self):
        hit("_v_pressure_grid")
        return self.base.pressure_grid

    def _v_temperature_grid(self):
        hit("_v_temperature_grid")
        return self.base.temperature_grid

    def is_float(self):
        hit("is_float")
        return self.base.is_float()

    def read_double(self, wn):
        hit("read_double")
        return self.base.read_double(wn)

    def read_float(self, wn):
        hit("read_float")
        return self.base.read_float(wn)

    def have_data(self, wn):
        hit("have_data")
        return self.base.have_data(wn)

    def _v_number_broadener(self):
        hit("_v_number_broadener")
        return self.base.number_broadener

    def broadener_name(self, i):
        hit("broadener_name")
        return self.base.broadener_name(i)

    def absorption_cross_section(self, *a):
        hit("absorption_cross_section")
        return self.base.absorption_cross_section(*a)


class PyGasAbsorption(rf.GasAbsorption):
    def have_data(self, wn):
        hit("have_data")
        return True

    def _v_number_broadener(self):
        hit("_v_number_broadener")
        return 0

    def broadener_name(self, i):
        hit("broadener_name")
        return "none"

    def absorption_cross_section(self, wn, press, temp, vmr):
        hit("absorption_cross_section")
        if isinstance(temp, rf.DoubleWithUnit):
            return rf.DoubleWithUnit(1e-22, "cm^2")
        return rf.AutoDerivativeWithUnitDouble(rf.AutoDerivativeDouble(1e-22), "cm^2")


class PyLevel1b(rf.Level1bSampleCoefficient):
    """Delegates every function to a real Level 1B"""

    def __init__(self, base):
        super().__init__()
        self.base = base


def _delegate(name):
    def f(self, *a):
        hit(name)
        return getattr(self.base, name)(*a)
    return f


for _n in ["number_spectrometer", "latitude", "longitude", "sounding_zenith", "sounding_azimuth", "stokes_coefficient",
           "solar_zenith", "solar_azimuth", "altitude", "relative_velocity", "time", "radiance", "relative_azimuth",
           "signal", "number_sample", "spectral_coefficient", "spectral_variable", "sample_grid"]:
    setattr(PyLevel1b, _n, _delegate(_n))


class PyRaman(rf.RamanSiorisEffect):
    def __init__(self, atm, solar):
        super().__init__(SD, 1.0, 0, rf.DoubleWithUnit(30.0, "deg"), rf.DoubleWithUnit(10.0, "deg"),
                         rf.DoubleWithUnit(20.0, "deg"), atm, solar)

    def apply_effect(self, spec, grid):
        hit("apply_effect")

    def notify_update(self, *a):
        hit("notify_update")
        return super().notify_update(*a)

    def state_vector_name_i(self, i):
        hit("state_vector_name_i")
        return "raman"


class PyObservationSv(rf.ObservationSvImpBase):
    def __init__(self):
        super().__init__()
        self.init(np.array([1.0, 1.0]))

    def _v_num_channels(self):
        hit("_v_num_channels")
        return 1

    def spectral_domain(self, i):
        hit("spectral_domain")
        return sd5()

    def update_sub_state_hook(self):
        hit("update_sub_state_hook")

    def radiance(self, i, skip_jacobian=False):
        hit("radiance")
        return rf.Spectrum(sd5(), rf.SpectralRange(A_MAT @ X_TRUE, UNIT, np.full(5, 0.01)))

    def _v_sub_state_identifier(self):
        return "pyobservation"

    def state_vector_name_i(self, i):
        return f"pyobservation {i}"


class PyStandardForwardModel(rf.StandardForwardModel):
    def __init__(self, *args):
        super().__init__(*args)

    def radiance(self, i, skip_jacobian=False):
        hit("radiance")
        return super().radiance(i, skip_jacobian)

    def setup_grid(self):
        hit("setup_grid")
        super().setup_grid()

    def spectral_domain(self, i):
        hit("spectral_domain")
        return super().spectral_domain(i)

    def _v_num_channels(self):
        hit("_v_num_channels")
        return super()._v_num_channels()


class PySubStateCorrection(rf.SubStateVectorArrayInstrumentCorrection):
    def __init__(self):
        super().__init__()
        self.init(np.array([0.1]), rf.StateMappingLinear())

    def apply_correction(self, grid, pixels, rad):
        hit("apply_correction")

    def _v_sub_state_identifier(self):
        return "pysubstate"

    def state_vector_name_i(self, i):
        return "pysubstate 0"


class PySpectralGrid(rf.ForwardModelSpectralGrid):
    """Overrides the grid functions (not virtual before F0 step 9, bug 22)"""

    def high_resolution_grid(self, i):
        hit("high_resolution_grid")
        return SD

    def low_resolution_grid(self, i):
        hit("low_resolution_grid")
        return SD


_CFG = []


def cfg():
    """The lambertian configuration fixture, read once and used read only"""
    if not _CFG:
        _CFG.append(rf.read_shelve(serialized_test_data_dir + "lambertian_example_config.bin.gz"))
    return _CFG[0]


def mini_model(rt=None, window=None, sampling=None, ils=None, correction=None, effect=None, cls=None):
    """A StandardForwardModel on the identity-ILS instrument, set up and run
    once. It holds what it is given, in C++"""
    grid = rf.SampleGridSpectralDomain(SD, "Test band")
    ils = ils or rf.IdentityIls(grid)
    inst = rf.IlsInstrument([ils], [[correction]] if correction else [[]])
    args = [inst, window or WINDOW, rt or PyRt(), sampling or rf.IdentitySpectrumSampling(1)]
    if effect:
        args.append([[effect]])
    fm = (cls or rf.StandardForwardModel)(*args)
    fm.setup_grid()
    fm.radiance(0)
    return fm


# ---------------------------------------------------------------------------
# The scenarios
# ---------------------------------------------------------------------------

class Case:
    """obj: the Python object; holder: what keeps it alive in C++ (None if
    C++ holds it by a weak or raw pointer only); run(): makes C++ call the
    overrides, without naming obj; overrides: names that run() must have
    called; boom: the override that raises when it is in RAISE; after_drop:
    for a holder of None, what to run once obj is destroyed (it must not
    crash and calls nothing); keep_note: why nothing holds the object when
    holder is None"""

    def __init__(self, obj, holder, run, overrides, boom, keep_note="", after_drop=None):
        self.obj = obj
        self.holder = holder
        self.run = run
        self.overrides = set(overrides)
        self.boom = boom
        self.keep_note = keep_note
        self.after_drop = after_drop


SCENARIOS = {}


def scenario(*names):
    def deco(f):
        for n in names:
            SCENARIOS[n] = f
        return f
    return deco


def solve(solver):
    """Run the solver of a harness again from the same start. Only the
    solver is named, so what it holds in C++ is what the call uses"""
    solver.problem.parameters = np.ones(solver.problem.expected_parameter_size)
    solver.solve()


def harness(state=None, fm=None, obs=None, nlls_cls=None):
    """The little retrieval: a PyState, a PyForwardModel and PyObservation
    in a MaxAPosterioriSqrtConstraint solved by a Levenberg-Marquardt solver.
    Returns the solver, the constraint and the state vector, the three
    C++ objects; nothing in Python names the objects it was made from"""
    state = state if state is not None else PyState()
    sv = rf.StateVector()
    sv.add_observer_and_keep_reference(state)
    fm = fm if fm is not None else PyForwardModel(state)
    obs = obs if obs is not None else PyObservation()
    if isinstance(obs, rf.ObservationSvImpBase):
        sv.add_observer_and_keep_reference(obs)
    n = sv.observer_claimed_size
    mp = rf.MaxAPosterioriSqrtConstraint([fm], [obs], sv, np.ones(n), np.eye(n) * 1e-3)
    nlls = (nlls_cls or rf.NLLSMaxAPosteriori)(mp)
    return rf.NLLSSolverLM(nlls, 10), mp, sv


@scenario("ForwardModel")
def _fm():
    state = PyState()
    fm = PyForwardModel(state)
    solver, mp, sv = harness(state=state, fm=fm)
    return Case(fm, solver, lambda: solve(solver), {"radiance"}, "radiance")


@scenario("Observation")
def _obs():
    obs = PyObservation()
    solver, mp, sv = harness(obs=obs)
    return Case(obs, solver, lambda: solve(solver), {"radiance"}, "radiance")


@scenario("GenericStateImpBase")
def _state():
    st = PyState()
    sv = rf.StateVector()
    sv.add_observer_and_keep_reference(st)

    def run():
        sv.update_state(np.array([3.0, 4.0]))
        list(sv.state_vector_name)

    return Case(st, sv, run, {"update_sub_state", "update_sub_state_hook", "state_vector_name_i", "notify_update"}, "update_sub_state_hook")


@scenario("StateMapping")
def _mapping():
    mp = PyMapping()
    st = PyMappedState(mp)
    sv = rf.StateVector()
    sv.add_observer_and_keep_reference(st)

    def run():
        sv.update_state(np.array([3.0, 4.0]))
        st.mapped_state

    return Case(mp, st, run, {"mapped_state"}, "mapped_state")


@scenario("NLLSMaxAPosteriori")
def _nlls():
    state = PyState()
    sv = rf.StateVector()
    sv.add_observer_and_keep_reference(state)
    mp = rf.MaxAPosterioriSqrtConstraint([PyForwardModel(state)], [PyObservation()], sv, np.array([1.0, 1.0]), np.eye(2) * 1e-3)
    nlls = PyCost(mp)
    solver = rf.NLLSSolverLM(nlls, 10)
    return Case(nlls, solver, lambda: solve(solver), {"parameters_different"}, "parameters_different")


@scenario("ObserverIterativeSolver")
def _obs_solver():
    solver, mp, sv = harness()
    o = PyObsSolver()
    solver.add_observer_and_keep_reference(o)
    return Case(o, solver, lambda: solve(solver), {"notify_update"}, "notify_update")


@scenario("ObserverMaxAPosterioriSqrtConstraint")
def _obs_map():
    solver, mp, sv = harness()
    o = PyObsMap()
    mp.add_observer_and_keep_reference(o)
    return Case(o, solver, lambda: solve(solver), {"notify_update"}, "notify_update")


@scenario("ObserverStateVector")
def _obs_sv():
    sv = rf.StateVector()
    o = PyObsSv()
    sv.add_observer_and_keep_reference(o)

    def run():
        sv.update_state(np.array([]))

    return Case(o, sv, run, {"notify_update"}, "notify_update")


@scenario("StateVectorObserver")
def _sv_observer():
    sv = rf.StateVector()
    o = PySvObserver()
    sv.add_observer_and_keep_reference(o)

    def run():
        sv.update_state(np.array([]))
        list(sv.state_vector_name)

    return Case(o, sv, run, {"notify_update", "state_vector_name"}, "notify_update")


@scenario("CacheInvalidatedObserver")
def _cache_observer():
    sv = rf.StateVector()
    o = PyCacheObserver()
    sv.add_cache_invalidated_observer(o)

    def run():
        sv.update_state(np.array([]))

    return Case(o, None, run, {"invalidate_cache"}, "invalidate_cache",
                "add_cache_invalidated_observer keeps a weak pointer and has no keep-reference form", after_drop=run)


@scenario("StackedRadianceMixin")
def _stacked():
    o = PyStacked()
    wr = weakref.ref(o)

    def run():
        wr().radiance_all()
        wr().spectral_domain_all()

    return Case(o, None, run, {"radiance", "spectral_domain", "_v_num_channels"}, "radiance",
                "nothing in C++ takes a StackedRadianceMixin: the base's own radiance_all and spectral_domain_all are the C++ callers")


def _pr():
    return cfg().pressure


@scenario("StandardForwardModel")
def _std_fm():
    fm = PyStandardForwardModel(rf.IlsInstrument([rf.IdentityIls(rf.SampleGridSpectralDomain(SD, "Test band"))]),
                                WINDOW, PyRt(), rf.IdentitySpectrumSampling(1))
    sv = rf.StateVector()
    fd = rf.FdForwardModel(fm, sv, np.zeros(0))

    def run():
        fd.setup_grid()
        fd.num_channels
        fd.spectral_domain(0)
        fd.radiance(0)

    return Case(fm, fd, run, {"radiance", "setup_grid", "spectral_domain", "_v_num_channels"}, "radiance")


@scenario("ObservationSvImpBase")
def _obs_sv_base():
    ob = PyObservationSv()
    solver, mp, sv = harness(obs=ob)
    return Case(ob, solver, lambda: solve(solver), {"radiance", "spectral_domain", "update_sub_state_hook"}, "radiance")


@scenario("RadiativeTransferImpBase")
def _rt():
    rt = PyRt()
    fm = mini_model(rt=rt)
    return Case(rt, fm, lambda: fm.radiance(0), {"reflectance"}, "reflectance")


@scenario("SpectralWindow")
def _window():
    w = PySpectralWindow()
    fm = mini_model(window=w)
    return Case(w, fm, lambda: fm.radiance(0), {"grid_indexes"}, "grid_indexes")


@scenario("SpectrumSampling")
def _sampling():
    ss = PySampling()
    fm = mini_model(sampling=ss)

    def run():
        fm.setup_grid()
        fm.radiance(0)

    return Case(ss, fm, run, {"spectral_domain", "need_interpolation"}, "spectral_domain")


@scenario("SpectrumEffectImpBase")
def _effect():
    e = PyEffect()
    fm = mini_model(effect=e)
    return Case(e, fm, lambda: fm.radiance(0), {"apply_effect"}, "apply_effect")


@scenario("InstrumentCorrection")
def _correction():
    c = PyCorrection()
    fm = mini_model(correction=c)
    return Case(c, fm, lambda: fm.radiance(0), {"apply_correction"}, "apply_correction")


@scenario("SampleGridImpBase")
def _sample_grid():
    g = PySampleGrid()
    fm = mini_model(ils=rf.IdentityIls(g))
    return Case(g, fm, lambda: fm.radiance(0), {"_v_pixel_grid"}, "_v_pixel_grid")


@scenario("IlsImpBase")
def _ils():
    ils = PyIls(rf.SampleGridSpectralDomain(SD, "Test band"))
    fm = mini_model(ils=ils)
    return Case(ils, fm, lambda: fm.radiance(0), {"apply_ils", "pixel_grid"}, "apply_ils")


@scenario("IlsFunction")
def _ils_function():
    f = PyIlsFunction()
    ils = rf.IlsGrating(sst.disp(), f, rf.DoubleWithUnit(20.0, "cm^-1"))
    hr = np.linspace(12840.0, 12920.0, 400)

    def run():
        ils.apply_ils(hr, np.ones(400), [0, 1, 2, 3])

    return Case(f, ils, run, {"ils"}, "ils")


@scenario("Altitude")
def _altitude():
    c = cfg()
    alt = PyAltitude(c.atmosphere.altitude_obj[0])
    rayleigh = rf.RayleighBodhaine(c.pressure, [alt], c.atmosphere.constant)
    return Case(alt, rayleigh, lambda: rayleigh.optical_depth_each_layer(13000.0, 0), {"gravity"}, "gravity")


@scenario("PressureImpBase")
def _pressure():
    p = PyPressure()
    vmr = rf.AbsorberVmrLevel(p, np.full(5, 1e-6), "CO2")
    return Case(p, vmr, lambda: vmr.volume_mixing_ratio(rf.AutoDerivativeDouble(5e4)), {"pressure_grid"}, "pressure_grid")


@scenario("TemperatureImpBase")
def _temperature():
    c = cfg()
    t = PyTemperature(c.temperature, c.pressure)
    h = rf.AltitudeHydrostatic(c.pressure, t, rf.DoubleWithUnit(30.0, "deg"), rf.DoubleWithUnit(0.0, "m"))
    return Case(t, h, lambda: h.altitude(rf.AutoDerivativeWithUnitDouble(rf.AutoDerivativeDouble(50000.0), "Pa")),
                {"temperature"}, "temperature")


@scenario("XSecTableImpBase")
def _xsec():
    c = cfg()
    table = PyXSecTable()
    vmr = rf.AbsorberVmrLevel(c.pressure, np.full(c.pressure.number_level, 1e-6), "CO2")
    ab = rf.AbsorberXSec([vmr], c.pressure, c.temperature, [c.atmosphere.altitude_obj[0]], [table])
    return Case(table, ab, lambda: ab.optical_depth_each_layer(1.5, 0), {"optical_depth_each_layer_unweighted"},
                "optical_depth_each_layer_unweighted")


@scenario("AbsorberXSec")
def _absorber():
    c = cfg()
    a = c.atmosphere
    vmr = rf.AbsorberVmrLevel(c.pressure, np.full(c.pressure.number_level, 1e-6), "CO2")
    table = rf.XSecTableSimple(sst.awu1([1.0, 2.0], "cm^-1"), rf.ArrayWithUnit_double_2(np.ones((2, 2)), "cm^2"), 1.0)
    ab = PyAbsorber(vmr, c.pressure, c.temperature, a.altitude_obj[0], table)
    atm = rf.AtmosphereStandard(ab, c.pressure, c.temperature, a.rayleigh, a.aerosol, a.relative_humidity, a.ground,
                                None, [a.altitude_obj[0]], a.constant)
    return Case(ab, atm, lambda: atm.optical_depth_wrt_rt(1.5, 0), {"optical_depth_each_layer"}, "optical_depth_each_layer")


def _aerosol_optical(ext=None, prop=None):
    c = cfg()
    n = c.pressure.number_level
    ext = ext or PyAerosolExtinction(c.pressure)
    prop = prop or PyAerosolProperty(n - 1)
    return rf.AerosolOptical([ext], [prop], c.pressure, c.atmosphere.relative_humidity, 13000.0)


def _aerosol_run(aer):
    def run():
        aer.extinction_optical_depth_each_layer(13000.0)
        aer.scattering_optical_depth_each_layer(13000.0)
        aer.pf_mom(13000.0, 0)
    return run


@scenario("AerosolExtinctionImpBase")
def _aerosol_extinction():
    ext = PyAerosolExtinction(cfg().pressure)
    aer = _aerosol_optical(ext=ext)
    return Case(ext, aer, _aerosol_run(aer), {"extinction_for_layer"}, "extinction_for_layer")


@scenario("AerosolPropertyImpBase")
def _aerosol_property():
    prop = PyAerosolProperty(cfg().pressure.number_level - 1)
    aer = _aerosol_optical(prop=prop)
    return Case(prop, aer, _aerosol_run(aer),
                {"extinction_coefficient_each_layer", "scattering_coefficient_each_layer", "phase_function_moment_each_layer"},
                "extinction_coefficient_each_layer")


@scenario("Absco")
def _absco():
    absco = PyAbsco(rf.AbscoAer(_DATA + "in/absco/aer/CO2_06200-06201_v0.0_init.nc"))
    ai = rf.AbscoInterpolator(absco, sst.awu1([50000.0, 80000.0], "Pa"), sst.aawu1([250.0, 260.0], "K"), sst.aawu2(np.zeros((1, 2))))
    return Case(absco, ai, lambda: ai.absorption_cross_section_noderiv(6200.5), {"table_scale", "read_double", "is_float"}, "table_scale")


@scenario("Level1bSampleCoefficient")
def _level1b():
    l1b = PyLevel1b(cfg().level_1b)
    wr = weakref.ref(l1b)
    rf.Level1bCache(l1b)

    def run():
        rf.Level1bCache(wr())

    return Case(l1b, None, run, {"number_spectrometer", "latitude", "radiance", "time", "stokes_coefficient"}, "radiance",
                "Level1bCache copies the values in its constructor and keeps no pointer to the source", after_drop=None)


@scenario("RamanSiorisEffect")
def _raman():
    c = cfg()
    solar = c.forward_model.find_subobject_of_type(rf.SolarModel)
    r = PyRaman(c.atmosphere, solar)
    fm = mini_model(effect=r)
    return Case(r, fm, lambda: fm.radiance(0), {"apply_effect"}, "apply_effect")


@scenario("AbsorberVmrImpBase")
def _vmr():
    c = cfg()
    v = PyVmr(rf.AbsorberVmrLevel(c.pressure, np.full(c.pressure.number_level, 1e-6), "CO2"), c.pressure)
    table = rf.XSecTableSimple(sst.awu1([1.0, 2.0], "cm^-1"), rf.ArrayWithUnit_double_2(np.ones((2, 2)), "cm^2"), 1.0)
    ab = rf.AbsorberXSec([v], c.pressure, c.temperature, [c.atmosphere.altitude_obj[0]], [table])
    return Case(v, ab, lambda: ab.optical_depth_each_layer(1.5, 0), {"volume_mixing_ratio"}, "volume_mixing_ratio")


@scenario("SubStateVectorArrayInstrumentCorrection")
def _sub_state_correction():
    c = PySubStateCorrection()
    fm = mini_model(correction=c)
    sv = rf.StateVector()
    sv.add_observer_and_keep_reference(c)

    def run():
        sv.update_state(np.array([0.2]))
        fm.radiance(0)

    return Case(c, (fm, sv), run, {"apply_correction"}, "apply_correction")


@scenario("ForwardModelSpectralGrid")
def _spectral_grid():
    fm = mini_model()
    # with the model's parts, and no setup_grid() in run(): setup_grid
    # replaces the grid with a new C++ one
    grid = PySpectralGrid(fm.instrument, fm.spectral_window, fm.spectrum_sampling)
    fm.spectral_grid = grid
    return Case(grid, fm, lambda: fm.radiance(0), {"high_resolution_grid"}, "high_resolution_grid")


@scenario("ObserverPtrNamedSpectrum")
def _obs_ptr_spectrum():
    ob = PyObsPtrSpectrum()
    fm = mini_model()
    fm.add_observer_and_keep_reference(ob)
    return Case(ob, fm, lambda: fm.radiance(0), {"notify_update"}, "notify_update")


@scenario("ObserverNamedSpectrumVector")
def _obs_spectrum_vector():
    # a fresh copy: the observer is kept by the RT, which must go with it
    rt = rf.read_shelve(serialized_test_data_dir + "lambertian_example_config.bin.gz").rt
    ob = PyObsSpectrumVector()
    rt.add_observer_and_keep_reference(ob)
    return Case(ob, rt, lambda: rt.reflectance(SD, 0), {"notify_update"}, "notify_update")


# ---------------------------------------------------------------------------
# The generic tests
# ---------------------------------------------------------------------------

# scenarios that a strict xfail holds: name -> (reason, whether the pickle
# test is held too). Each has its own test of the bug below.
XFAIL_SCENARIO = {}

# What pickling the Python subclass does, where it is not a round trip
PICKLE_EXPECT = {
    "ObserverIterativeSolver": "TypeError",
    "ObserverMaxAPosterioriSqrtConstraint": "TypeError",
    "ObserverNamedSpectrumVector": "TypeError",
    "ObserverPtrNamedSpectrum": "TypeError",
    "ObserverStateVector": "TypeError",
}
# pickle held by a strict xfail: name -> reason
PICKLE_XFAIL = {
    "Observation": "bug 110: Observation.i has no %fp_director_serialization, pickling a Python subclass "
                   "raises 'unregistered class'",
    "SubStateVectorArrayInstrumentCorrection": "bug 106: the template isn't registered for serialization",
    "NLLSMaxAPosteriori": "bug 110: the problem holds a Python Observation, which cannot be pickled",
}

# the scenarios in the order of the plan: the bases refractor-muses
# subclasses first
NAMES = sorted(SCENARIOS, key=lambda n: (n not in sdt.MUSES_BASES, n))


def _params(test, pickle_test=False):
    out = []
    for n in NAMES:
        marks = []
        if n in XFAIL_SCENARIO and (not pickle_test or XFAIL_SCENARIO[n][1]):
            marks.append(pytest.mark.xfail(strict=True, reason=XFAIL_SCENARIO[n][0]))
        if pickle_test and n in PICKLE_XFAIL:
            marks.append(pytest.mark.xfail(strict=True, reason=PICKLE_XFAIL[n]))
        out.append(pytest.param(n, marks=marks, id=n))
    return out


def _call(f, *a):
    """Call f; a RecursionError (the symptom of a virtual the .i file does not
    declare) becomes a short AssertionError, since pytest takes half a minute
    to format a thousand frames"""
    # the unwinding of a thousand frames of C++ and Python takes 25 seconds:
    # a limit a little above the depth of a normal call is enough
    depth, frame = 0, sys._getframe()
    while frame is not None:
        depth, frame = depth + 1, frame.f_back
    old = sys.getrecursionlimit()
    sys.setrecursionlimit(depth + 150)
    try:
        return f(*a)
    except RecursionError:
        raise AssertionError("RecursionError in a director call") from None
    finally:
        sys.setrecursionlimit(old)


def _build(name):
    return _call(SCENARIOS[name])


# Origin: plan FT3(e), DR10.
@pytest.mark.parametrize("name", _params("called"))
def test_override_called_from_cpp(name):
    c = _build(name)
    # each override is one the Python subclass defines itself
    assert c.overrides <= {n for k in type(c.obj).__mro__ if k.__module__ == __name__ for n in vars(k)}
    CALLS.clear()
    _call(c.run)
    missing = c.overrides - set(CALLS)
    assert not missing, f"{name}: C++ did not call {sorted(missing)}; called {sorted(set(CALLS))}"


# Origin: plan FT3(e), DR10.
@pytest.mark.parametrize("name", _params("raises"))
def test_exception_raised_through_cpp(name):
    c = _build(name)
    RAISE.add(c.boom)
    with pytest.raises(Boom):
        _call(c.run)
    # no crash, and a new object of the scenario works once nothing raises
    RAISE.clear()
    CALLS.clear()
    c2 = _build(name)
    _call(c2.run)
    assert c.boom in CALLS


# Origin: plan FT3(e), DR10.
@pytest.mark.parametrize("name", _params("kept"))
def test_kept_alive_by_cpp(name):
    c = _build(name)
    wr = weakref.ref(c.obj)
    run, holder, after_drop, boom = c.run, c.holder, c.after_drop, c.boom
    del c
    gc.collect()
    if holder is None:
        # C++ does not own it: it is destroyed when Python drops it, and C++
        # goes on without it
        assert wr() is None, f"{name}: still alive without a holder"
        if after_drop is not None:
            CALLS.clear()
            after_drop()
            assert not CALLS
        return
    assert wr() is not None, f"{name}: the Python object was destroyed while C++ holds it"
    CALLS.clear()
    _call(run)
    assert boom in CALLS, f"{name}: {boom} not called after Python dropped its reference"
    del run, holder
    gc.collect()
    assert wr() is None, f"{name}: the Python object outlives its holder"


def _pickle_outcome(obj):
    """What pickling the object does: 'round trip' (same Python class back,
    with its attributes) or the exception's type name"""
    try:
        back = pickle.loads(pickle.dumps(obj))
    except BaseException as e:
        return type(e).__name__
    if type(back) is not type(obj):
        return f"class lost ({type(back).__name__})"
    if sorted(back.__dict__) != sorted(obj.__dict__):
        return "attributes lost"
    return "round trip"


# Origin: plan FT3(e), DR10. Recorded in PICKLE_EXPECT: the Python subclass of
# a class with %pickle_serialization comes back as the same Python class with
# its attributes; the Observer templates have no pickle support (TypeError).
@pytest.mark.parametrize("name", _params("pickle", pickle_test=True))
def test_pickle_python_subclass(name):
    c = _build(name)
    assert _pickle_outcome(c.obj) == PICKLE_EXPECT.get(name, "round trip")


# ---------------------------------------------------------------------------
# What the generated list says
# ---------------------------------------------------------------------------

DIRECTORS = sdt.directors()
DIRECTOR_NAMES = [d["name"] for d in DIRECTORS]
KEPT = [d["name"] for d in DIRECTORS if d["name"] not in sdt.LOSES_TRAMPOLINE]


# Origin: plan FT3(e), DR10, F5 step 5a. The plan counts 51 directors, of
# which 13 and the Observer of NamedSpectrum by reference lose their trampoline.
def test_director_count():
    assert len(DIRECTORS) == 51
    assert len(set(DIRECTOR_NAMES)) == 51
    assert sdt.LOSES_TRAMPOLINE <= set(DIRECTOR_NAMES)
    assert len(sdt.LOSES_TRAMPOLINE) == 14
    assert len(KEPT) == 37


# Origin: plan FT3(e), DR10. Every director that keeps its trampoline is
# either covered by a scenario above or in COVERAGE with the reason, and
# nothing else is in either.
def test_every_kept_director_accounted():
    assert set(sdt.COVERAGE) == set(KEPT)
    covered = {n for n, why in sdt.COVERAGE.items() if why is None}
    assert covered == set(SCENARIOS)
    for n, why in sdt.COVERAGE.items():
        assert why is None or len(why) > 20, n
    assert set(XFAIL_SCENARIO) <= set(SCENARIOS)
    for n in KEPT:
        assert hasattr(rf, n) or n == "ObserverNamedSpectrumVector", n


# Origin: plan FT3(e), DR10. The 19 bases refractor-muses subclasses (an AST
# scan of its python and tests directories) are directors that keep their
# trampoline, and are the first scenarios.
def test_muses_bases():
    assert len(sdt.MUSES_BASES) == 19
    assert set(sdt.MUSES_BASES) <= set(KEPT)
    assert NAMES[:19] == sorted(sdt.MUSES_BASES)
    found = {}
    for root in ("/data2/smythdata/refractor-muses/python", "/data2/smythdata/refractor-muses/tests"):
        for d, _, files in os.walk(root):
            for f in files:
                if f.endswith(".py"):
                    with open(os.path.join(d, f), errors="ignore") as fh:
                        for line in fh:
                            m = re.match(r"\s*class\s+(\w+)\(([^)]*)\)", line)
                            for b in (m.group(2).split(",") if m else ()):
                                mm = re.match(r"\s*rf\.(\w+)\s*$", b)
                                if mm and mm.group(1) in DIRECTOR_NAMES:
                                    found[mm.group(1)] = m.group(1)
    # without the refractor-muses checkout the scan finds nothing
    assert not found or set(found) == set(sdt.MUSES_BASES)


# Origin: plan FT3(e), DR10, the registration of directors for pickling: a
# class that has %pickle_serialization and a director needs
# %fp_director_serialization in its .i file, else a Python subclass fails
# with "unregistered class".
def _registered():
    reg = set()
    for f in sct.interface_files():
        with open(f) as fh:
            for m in re.finditer(r"%fp_director_serialization\(\s*\w+\s*,\s*(\w+)\s*\)", fh.read()):
                reg.add(m.group(1))
    return reg


@pytest.mark.parametrize("name", [
    pytest.param(n, marks=pytest.mark.xfail(strict=True, reason=PICKLE_XFAIL["Observation"]) if n == "Observation" else [])
    for n in KEPT if sct.swig_classes().get(n, {}).get("pickle")])
def test_pickling_director_is_registered(name):
    assert name in _registered()


# The generated module lists what `import *` exports in %python_export;
# named_spectrum.i listed "ObserverNamedSpectrum" twice and not the vector
# observer (a strict xfail until fixed).
# Origin: plan FT3(e), DR10, F0 step 9, bug 105
def test_vector_observer_exported():
    assert hasattr(rf, "ObserverNamedSpectrumVector")


# Origin: plan FT3(e), DR10, bug 108. ils_grating.i declared a constructor
# with a plain number for the half width that ils_grating.h does not have:
# SWIG converted the number to a DoubleWithUnit without a unit and apply_ils
# then failed converting it to cm^-1 (a strict xfail until F0 step 9a). The
# constructor is gone: a plain number is refused, a half width with a unit
# works.
def test_ils_grating_half_width_as_number():
    with pytest.raises(TypeError):
        rf.IlsGrating(sst.disp(), sst.ils_linear_table(), 20.0)
    ils = rf.IlsGrating(sst.disp(), sst.ils_linear_table(), rf.DoubleWithUnit(20.0, "cm^-1"))
    r = ils.apply_ils(np.linspace(12800.0, 12960.0, 800), np.ones(800), [10, 11, 12])
    assert r.shape == (3,)


# Origin: F0 step 9a, bug 107. AbsorberVmrImpBase.i didn't declare
# vmr_grid, so C++ (AbsorberXSec) calling it on a Python subclass ended in
# RecursionError (the AbsorberVmrImpBase scenario was a strict xfail). Now
# the base's vmr_grid works through the director, and an override of it is
# the one C++ calls.
def test_absorber_vmr_imp_base_vmr_grid_override():
    c = cfg()

    class PyVmrGrid(PyVmr):
        def vmr_grid(self, p, gtype=rf.Pressure.INCREASING_PRESSURE):
            hit("vmr_grid")
            return self.base.vmr_grid(p, gtype)

    plain = PyVmr(rf.AbsorberVmrLevel(c.pressure, np.full(c.pressure.number_level, 1e-6), "CO2"), c.pressure)
    assert plain.vmr_grid(c.pressure).value == pytest.approx(np.full(c.pressure.number_level, 1e-6))
    v = PyVmrGrid(rf.AbsorberVmrLevel(c.pressure, np.full(c.pressure.number_level, 1e-6), "CO2"), c.pressure)
    table = rf.XSecTableSimple(sst.awu1([1.0, 2.0], "cm^-1"), rf.ArrayWithUnit_double_2(np.ones((2, 2)), "cm^2"), 1.0)
    ab = rf.AbsorberXSec([v], c.pressure, c.temperature, [c.atmosphere.altitude_obj[0]], [table])
    CALLS.clear()
    od = ab.optical_depth_each_layer(1.5, 0)
    assert "vmr_grid" in CALLS
    assert np.all(np.isfinite(od.value))


# The other functions with a default in C++ that a Python class may override:
# C++ calls the override. script/director_virtual_check.py checks that SWIG's
# directors have them all.
# Origin: bug 107, handoff question 30
def test_pressure_max_number_level_override():
    class PyMaxLevel(PyPressure):
        def _v_max_number_level(self):
            hit("_v_max_number_level")
            return 17

    assert rf.PressureWithCloudHandling(PyPressure(), 5e4).max_number_level == 5
    assert rf.PressureWithCloudHandling(PyMaxLevel(), 5e4).max_number_level == 17
    assert "_v_max_number_level" in CALLS


def test_temperature_grid_override():
    c = cfg()

    class PyGrid(PyTemperature):
        def temperature_grid(self, p, gtype=rf.Pressure.INCREASING_PRESSURE):
            hit("temperature_grid")
            return self.base.temperature_grid(p, gtype)

    vmr = rf.AbsorberVmrLevel(c.pressure, np.full(c.pressure.number_level, 1e-6), "CO2")
    table = rf.XSecTableSimple(sst.awu1([1.0, 2.0], "cm^-1"), rf.ArrayWithUnit_double_2(np.ones((2, 2)), "cm^2"), 1.0)
    od = [rf.AbsorberXSec([vmr], c.pressure, t, [c.atmosphere.altitude_obj[0]], [table]).optical_depth_each_layer(1.5, 0).value
          for t in (PyTemperature(c.temperature, c.pressure), PyGrid(c.temperature, c.pressure))]
    assert CALLS.count("temperature_grid") > 0
    assert od[0] == pytest.approx(od[1])


def test_temperature_important_pressure_level_override():
    c = cfg()

    class PyLevels(PyTemperature):
        def _v_important_pressure_level(self):
            hit("_v_important_pressure_level")
            return sst.awu1([3e4, 6e4], "Pa")

    vmr = rf.AbsorberVmrLevel(c.pressure, np.full(c.pressure.number_level, 1e-6), "CO2")
    absco = rf.AbscoAer(_DATA + "in/absco/aer/CO2_06200-06201_v0.0_init.nc")
    ab = rf.AbsorberAbsco([vmr], c.pressure, PyLevels(c.temperature, c.pressure), [c.atmosphere.altitude_obj[0]], [absco],
                          c.atmosphere.constant)
    assert np.all(np.isfinite(ab.optical_depth_each_layer(6200.5, 0).value))
    assert "_v_important_pressure_level" in CALLS


# A Python subclass that doesn't override them: C++ gets the C++ version (it
# called itself without end)
def test_temperature_defaults():
    c = cfg()
    t = PyTemperature(c.temperature, c.pressure)
    assert t.temperature_grid(c.pressure).value.value == pytest.approx(c.temperature.temperature_grid(c.pressure).value.value)
    assert len(t.important_pressure_level.value) == 0
    rh = rf.RelativeHumidity(c.absorber, t, c.pressure)
    assert np.all(np.isfinite(rh.relative_humidity_grid.value))


# Origin: bug 106, handoff question 30
def test_substate_vector_array_attached_to_a_state_vector():
    c = PySubStateCorrection()
    sv = rf.StateVector()
    sv.add_observer(c)
    sv.update_state(np.array([0.25]))
    assert c.coefficient.value == pytest.approx([0.25])
    assert list(sv.state_vector_name) == ["pysubstate 0"]
    sv.remove_observer(c)


def test_level_1b_sample_grid_override():
    # PyLevel1b overrides sample_grid, which Level1bSampleCoefficient has
    b = PyLevel1b(cfg().level_1b)
    grid = rf.Level1bAverage([b]).sample_grid(0)
    assert "sample_grid" in CALLS
    assert np.array_equal(grid.data, b.base.sample_grid(0).data)


def test_radiance_all_overrides():
    class PyObsAll(PyObservation):
        def radiance_all(self, skip_jacobian=False):
            hit("obs radiance_all")
            return rf.Spectrum(sd5(), rf.SpectralRange(3 * A_MAT @ X_TRUE, UNIT, np.full(5, 0.02)))

    class PyFmAll(PyStandardForwardModel):
        def radiance_all(self, skip_jacobian=False):
            hit("fm radiance_all")
            return rf.Spectrum(sd5(), rf.SpectralRange(rf.ArrayAd_double_1(2 * A_MAT @ X_TRUE, 2 * A_MAT), UNIT))

    fm = PyFmAll(rf.IlsInstrument([rf.IdentityIls(rf.SampleGridSpectralDomain(SD, "Test band"))]), WINDOW, PyRt(),
                 rf.IdentitySpectrumSampling(1))
    _, m, sv = harness(fm=fm, obs=PyObsAll())
    m.parameters = np.ones(sv.observer_claimed_size)
    assert m.measurement == pytest.approx(3 * A_MAT @ X_TRUE)
    assert "obs radiance_all" in CALLS
    assert m.model == pytest.approx(2 * A_MAT @ X_TRUE)
    assert "fm radiance_all" in CALLS


# Origin: plan FT3(e), DR10, DR17. GasAbsorption keeps its trampoline but nothing in
# C++ takes a plain one: AbsorberAbsco takes Absco.
def test_gas_absorption_rejected_by_absorber_absco():
    c = cfg()
    vmr = rf.AbsorberVmrLevel(c.pressure, np.full(c.pressure.number_level, 1e-6), "CO2")
    with pytest.raises(TypeError):
        rf.AbsorberAbsco([vmr], c.pressure, c.temperature, [c.atmosphere.altitude_obj[0]], [PyGasAbsorption()], c.atmosphere.constant)


# A Python override that returns something that isn't an array of the right
# rank, called from C++ (NLLSProblem::cost calls residual()): the directorout
# typemap set the TypeError but went on with a null numpy object, a crash.
# Now the TypeError comes back to the caller, and the next call works.
# Origin: plan F0 step 10
@pytest.mark.parametrize("bad", ["not an array", np.zeros((5, 1)), np.array(1.0)], ids=["str", "rank2", "rank0"])
def test_override_returning_a_bad_array_is_a_type_error(bad):
    class PyResidual(rf.NLLSMaxAPosteriori):
        result = bad

        def _v_residual(self):
            return self.result

    _solver, mp, _sv = harness()
    nlls = PyResidual(mp)
    with pytest.raises(TypeError, match="expecting type  Array<double,1>"):
        nlls.cost  # noqa: B018 (the property calls residual() from C++)
    nlls.result = np.ones(5)
    assert nlls.cost == pytest.approx(2.5)


# Origin: the review of Phase FD, 2026-12-29: with deep copies in C++ an
# effect written in Python changed a temporary object
def test_python_effect_changes_the_spectrum():
    class Doubles(PyEffect):
        def apply_effect(self, spec, grid):
            data = spec.spectral_range.data_ad
            for i in range(data.rows):
                data[i] = data[i] * 2.0

    # Kept, as the forward model has no reference to the Python side
    e, e2 = PyEffect(), Doubles()
    once = mini_model(effect=e).radiance(0).value.copy()
    twice = mini_model(effect=e2).radiance(0).value.copy()
    assert np.all(once != 0)
    np.testing.assert_allclose(twice, 2 * once, rtol=1e-12)
