# Contract tests for the way refractor-muses uses framework (plan FT6; claude_notes/modernization_plan.md
# section 3.3 and step FT6, claude_notes/design_review_2026_12/muses_usage.md), written against framework alone
# (this file must not import refractor.muses). Each test records what SWIG does TODAY for a pattern
# refractor-muses relies on, so a break for refractor-muses is seen without running it. Under nanobind (F5) the
# same file is the early warning: a test whose pattern a design row removes on purpose says so in its comment.
#
# `# muses: <path>:<line>` names where refractor-muses (/data2/smythdata/refractor-muses, branch maap_work @
# 7ea4414f, 2026-12-07) does the thing; paths are relative to python/refractor/ unless they start with tests/.
import abc
import copy
import gc
import pickle
import subprocess
import sys
import textwrap
import os
import types

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *
from test_support.crash_support import assert_crashed

# ---------------------------------------------------------------------------
# The names. How the lists were made (2026-12-07):
#   grep -rhoE '\brf\.[A-Za-z_][A-Za-z_0-9]*' /data2/smythdata/refractor-muses/python | sort -u   (116 names)
#   the same over /data2/smythdata/refractor-muses/tests, minus the first list                    (20 more: 136)
# plus the `from refractor.framework import ...` forms and `refractor.framework.<module>` imports, which are in
# MODULE_LEVEL_NAMES and the tests below. Every name is asserted to exist except those listed as removed on
# purpose (DR8: reached only by python/refractor/omi/config, which is removed with its two tests) and those only
# mentioned in a comment of refractor-muses.
USED_NAMES = frozenset((
    'AbscoAer', 'Absorber', 'AbsorberAbsco', 'AbsorberVmr', 'AbsorberVmrLevel', 'AbsorberXSec', 'Altitude',
    'AltitudeHydrostatic', 'ArrayAd', 'ArrayAd_double_1', 'ArrayAd_double_2', 'ArrayAdWithUnit_double_1',
    'ArrayAdWithUnit_double_2', 'ArrayWithUnit', 'ArrayWithUnit_double_1', 'ArrayWithUnit_double_2',
    'ArrayWithUnit_double_3', 'ArrayWithUnit_double_4', 'AtmosphereStandard', 'AutoDerivativeDouble',
    'AutoDerivativeWithUnitDouble', 'CacheInvalidatedObserver', 'CloudFraction', 'CloudFractionFromState',
    'Constant', 'conversion', 'cross_section_file_conversion_factors', 'cross_section_filenames',
    'DefaultConstant', 'director', 'DispersionPolynomial', 'DoubleWithUnit', 'EmpiricalOrthogonalFunction',
    'ForwardModel', 'ForwardModelSpectralGrid', 'ForwardModelWithCloudHandling', 'GenericState',
    'GenericStateImpBase', 'Ground', 'GroundLambertian', 'GroundWithCloudHandling', 'IdentityIls', 'Ils',
    'IlsFastApply', 'IlsGrating', 'IlsInstrument', 'IlsTableLinear', 'Instrument', 'InstrumentCorrection',
    'Level1b', 'Level1bSampleCoefficient', 'LidortRt', 'LinearInterpolateAutoDerivative', 'LRadRt',
    'MaxAPosterioriSqrtConstraint', 'MusesUipSimConfig', 'NLLSMaxAPosteriori', 'Observation',
    'ObservationSvImpBase', 'ObserverMaxAPosterioriSqrtConstraint', 'ObserverPtrNamedSpectrum',
    'ObserverStateVector', 'PCABinning', 'PCARt', 'Pcloud', 'PcloudDirect', 'Pressure', 'PressureSigma',
    'PressureWithCloudHandling', 'PythonFpLogger', 'RadianceScalingSvMusesFit', 'RadiativeTransfer',
    'RadiativeTransferImpBase', 'RamanSiorisEffect', 'Rayleigh', 'RayleighBodhaine', 'RelativeHumidity',
    'SampleGridSpectralDomain', 'ScaleCloud', 'ScaleCloudDirect', 'SolarDopplerShift', 'SolarModel',
    'SolarReferenceSpectrum', 'SpectralBound', 'SpectralDomain', 'SpectralRange', 'SpectralWindow',
    'SpectralWindowRange', 'Spectrum', 'SpectrumEffect', 'SpectrumSampling', 'SpectrumSamplingFixedSpacing',
    'StackedRadianceMixin', 'StandardForwardModel', 'StateMapping', 'StateMappingAtIndexes',
    'StateMappingBasisMatrix', 'StateMappingComposite', 'StateMappingLinear', 'StateMappingLog',
    'StateVector', 'StokesCoefficientConstant', 'strategy_list', 'SubStateVectorArray',
    'SubStateVectorObserver', 'SurfaceTemperature', 'SurfaceTemperatureDirect', 'Temperature',
    'TemperatureLevel', 'TemperatureLevelOffset', 'Time', 'Unit', 'vector_auto_derivative', 'XSecTable',
    'XSecTableSimple', 'XSecTableTempDep',
))

# Used only by refractor-muses' tests/ (not by python/).
TEST_ONLY_NAMES = frozenset((
    'Absco', 'AbsorberVmrLevelScaled', 'BlitzArray_double_1', 'BlitzArray_double_2', 'BlitzArray_double_3',
    'BlitzArray_float_3', 'find_config_function', 'HdfFile', 'load_config_module', 'process_config',
    'read_shelve', 'SolarAbsorptionAndContinuum', 'SolarAbsorptionTable', 'SolarContinuumTable',
    'SolarDopplerShiftPolynomial', 'vector_absorber_vmr', 'vector_spectrum_effect', 'vector_string',
    'vector_vector_spectrum_effect', 'write_shelve',
))

# Reached only by omi/config, removed on purpose (plan DR8): listed, not asserted.
#   rf.MusesUipSimConfig, rf.strategy_list; and the import forms `from refractor.framework import creator,
#   refractor_config` and `from refractor.framework.factory import creator, param`
# load_config_module, find_config_function and process_config: only in tests/unit/raman_effect_test.py, one of
#   omi/config's two tests; since F1 step 14 they are in refractor.framework.executor and .factory
REMOVED_ON_PURPOSE = frozenset(("MusesUipSimConfig", "strategy_list", "load_config_module", "find_config_function",
                                "process_config"))
REMOVED_FROM_IMPORTS = frozenset(("creator", "refractor_config"))

# Only in comments of refractor-muses (muses/muses_oss_atmosphere.py:86 "rf.ArrayAd like we typically do",
# muses/muses_observation.py:725 "rf.SubStateVectorArray parent"): not asserted.
COMMENT_ONLY = frozenset(("ArrayAd", "SubStateVectorArray"))

# Names reached beyond the bound classes (plan FT6 "After the sitting", DR34).
MODULE_LEVEL_NAMES = ["cross_section_filenames", "cross_section_file_conversion_factors", "director",
                      "write_shelve", "read_shelve"]

# The bases refractor-muses (python/ and tests/) subclasses in Python: (base, where).
SUBCLASSED_BASES = [
    ("ForwardModel", "muses/compare_forward_model.py:17, forward_model_combine.py:38, muses_py_fm/muses_forward_model.py:50,206"),
    ("StandardForwardModel", "muses/irk_forward_model.py:210"),
    ("ObservationSvImpBase", "muses/muses_observation.py:141"),
    ("StackedRadianceMixin", "muses/forward_model_combine.py:12"),
    ("RadiativeTransferImpBase", "muses/muses_radiative_transfer_vlidort.py:17, muses_radiative_transfer_oss.py:21"),
    ("StateMapping", "muses/state_mapping_update_array.py:7"),
    ("SpectralWindow", "muses/muses_spectral_window.py:26"),
    ("SpectrumSampling", "muses/muses_spectrum_sampling.py:6"),
    ("AbsorberXSec", "muses/muses_optical_depth.py:22"),
    ("GenericStateImpBase", "muses/emis_state.py:7, cloud_ext_state.py:7"),
    ("Altitude", "muses/muses_altitude_pge.py:17"),
    ("RamanSiorisEffect", "muses/muses_raman.py:29"),
    ("NLLSMaxAPosteriori", "muses/cost_function.py:19"),
    ("LinearInterpolateAutoDerivative", "muses/muses_reflectance_observation.py:106,131"),
    ("ObserverMaxAPosterioriSqrtConstraint", "muses_py_fm/uip_updater.py:20, muses_forward_model.py:33"),
    ("ObserverStateVector", "old_py_retrieve_wrapper/muses_ray_info.py:14"),
    ("CacheInvalidatedObserver", "muses/muses_altitude_pge.py:56 (instantiated and held, not subclassed in python/)"),
    ("ObserverPtrNamedSpectrum", "tests/unit/tropomi_fm_object_creator_test.py:80,89"),
    ("Level1bSampleCoefficient", "omi/level1.py:208"),
    ("Absco", "tests/refwrapper_lite/absco_files.py:52"),
]


# ---------------------------------------------------------------------------
# helpers


HERE = os.path.dirname(os.path.abspath(__file__))


def _sd(n=3, offset=0.0):
    return rf.SpectralDomain(np.arange(1.0, 1.0 + n) + offset, rf.Unit("nm"))


def _narrow_swin(fm):
    """a spectral window of 20 samples (the fixture's windows are in sample indexes), so a Debug build's
    StandardForwardModel.radiance takes a fraction of a second instead of 20"""
    ra = fm.spectral_window.range_array
    new = ra.value.copy()
    new[:, 0, 1] = new[:, 0, 0] + 19
    return rf.SpectralWindowRange(rf.ArrayWithUnit_double_3(new, ra.units))


def _spectrum(values, n=3):
    return rf.Spectrum(_sd(n), rf.SpectralRange(np.asarray(values, dtype=float), rf.Unit("sr^-1")))


def _run(code):
    return subprocess.run([sys.executable, "-c", textwrap.dedent(code)], capture_output=True, text=True)


class _Mixin:
    """a plain Python base, as OmiLevel1File is for OmiLevel1RadianceFile"""

    def __init__(self, tag):
        self.mixin_tag = tag

    def from_mixin(self):
        return "mixin " + self.mixin_tag


# ---------------------------------------------------------------------------
# the names


# Origin: plan FT6
def test_every_rf_name_exists():
    missing = sorted(n for n in USED_NAMES | TEST_ONLY_NAMES
                     if n not in REMOVED_ON_PURPOSE and n not in COMMENT_ONLY and not hasattr(rf, n))
    assert missing == []


# Origin: plan FT6
def test_names_counts():
    # 116 names in refractor-muses' python/, 136 with its tests/
    assert len(USED_NAMES) == 116
    assert len(USED_NAMES | TEST_ONLY_NAMES) == 136
    assert not (USED_NAMES & TEST_ONLY_NAMES)
    assert REMOVED_ON_PURPOSE <= USED_NAMES | TEST_ONLY_NAMES and COMMENT_ONLY <= USED_NAMES


# Origin: plan FT6, F1 step 2b, DR8
# The names refractor-muses reaches only from omi/config (removed on purpose, DR8) are not contract names, and
# so is not asserted that they exist; here only that the list has not grown without a decision.
def test_removed_on_purpose_names_are_the_listed_ones():
    assert REMOVED_ON_PURPOSE == {"MusesUipSimConfig", "strategy_list", "load_config_module",
                                  "find_config_function", "process_config"}
    assert REMOVED_FROM_IMPORTS == {"creator", "refractor_config"}


# Origin: plan FT6, DR34
# muses: python/refractor/tropomi/tropomi_fm_object_creator.py:410 (director), muses/cross_section_*:
# rf.cross_section_filenames; tests/unit/raman_effect_test.py:35-38; tests/unit/tropomi_fm_object_creator_test.py:122
@pytest.mark.parametrize("name", MODULE_LEVEL_NAMES)
def test_module_level_names_exist(name):
    assert hasattr(rf, name)


# Origin: plan FT6
# muses: python/refractor/muses/refractor_retrieve.py:159 (`from refractor.framework import FpLogger, PythonFpLogger`)
def test_logger_names_import_from_package():
    from refractor.framework import FpLogger, PythonFpLogger
    assert FpLogger is rf.FpLogger and PythonFpLogger is rf.PythonFpLogger


# Origin: plan FT6, DR8
# muses: python/refractor/tropomi/tropomi_fm_object_creator.py:410 and tropomi_swir_fm_object_creator.py:116
# rf.director.OSSForwardModel is a framework Python class that live muses code depends on.
def test_director_oss_forward_model_class_exists():
    assert isinstance(rf.director.OSSForwardModel, type)


# Origin: plan FT6
# muses: muses/cross_section_*: rf.cross_section_file_conversion_factors.get(...)
def test_cross_section_tables_are_dicts():
    assert isinstance(rf.cross_section_filenames, dict) and rf.cross_section_filenames
    assert isinstance(rf.cross_section_file_conversion_factors, dict)
    assert callable(rf.cross_section_file_conversion_factors.get)


# Origin: plan FT6
# muses: python/refractor/muses/*: every subclassed base of the table exists and is a class a Python class can derive from
@pytest.mark.parametrize("base,where", SUBCLASSED_BASES)
def test_subclassed_base_can_be_derived_from(base, where):
    cls = getattr(rf, base)
    assert isinstance(cls, type)
    derived = type("Derived" + base, (cls,), {})
    assert issubclass(derived, cls)


# ---------------------------------------------------------------------------
# ObservationSvImpBase: MusesObservation


class MusesObservationLike(rf.ObservationSvImpBase, metaclass=abc.ABCMeta):
    # muses: python/refractor/muses/muses_observation.py:141 (the ABCMeta metaclass; a passing case under
    # SWIG, an expected failure in F5), :212-218 (the optional in_map)
    def __init__(self, coeff, in_map=None):
        if in_map is None:
            super().__init__(coeff)
        else:
            super().__init__(coeff, in_map)
        self.updated = 0
        self.held_sd = _sd()
        self.held_mapping = rf.StateMappingLinear()
        self.held_swin = _swin()
        self.existing_obs = "cache"

    @abc.abstractproperty
    def instrument_name(self):
        raise NotImplementedError()

    def _v_num_channels(self):
        return 2

    def spectral_domain(self, sensor_index):
        return _sd(3, 10.0 * sensor_index)

    def radiance(self, sensor_index, skip_jacobian=False):
        return _spectrum(np.array([4.0, 5.0, 6.0]) * self.mapped_state.value[0])

    def desc(self):
        return "MusesObservationLike"

    def notify_update(self, sv):
        super().notify_update(sv)
        self.updated += 1

    def update_coeff_and_mapping(self, coeff, mp):
        # muses_observation.py:726
        self.init(coeff, mp)

    # muses: muses_observation.py:1065-1072 (own __getstate__, __setstate__)
    def __getstate__(self):
        d = self.__dict__.copy()
        del d["existing_obs"]
        return d

    def __setstate__(self, d):
        self.__dict__ = d
        self.existing_obs = None

class Concrete(MusesObservationLike):
    @property
    def instrument_name(self):
        return "CRIS"


def _make_observation_class():
    return Concrete
def _swin(lo=1.0, hi=2.5):
    swind = np.empty((1, 1, 2))
    swind[:, 0, 0] = lo
    swind[:, 0, 1] = hi
    return rf.SpectralWindowRange(rf.ArrayWithUnit_double_3(swind, rf.Unit("nm")))


# Origin: plan FT6
# muses: python/refractor/muses/muses_observation.py:141
def test_observation_subclass_with_abcmeta_is_constructed_and_called_from_cpp():
    Concrete = _make_observation_class()
    o = Concrete(np.array([1.0, 2.0]))
    assert type(o).__class__ is abc.ABCMeta
    assert o.instrument_name == "CRIS"
    # num_channels, spectral_domain_all and radiance_all are C++, calling the Python overrides
    assert o.num_channels == 2
    assert o.spectral_domain_all().data == pytest.approx([1.0, 2.0, 3.0, 11.0, 12.0, 13.0])
    assert o.radiance_all().spectral_range.data == pytest.approx([4.0, 5.0, 6.0, 4.0, 5.0, 6.0])
    # an abstract subclass can't be made
    with pytest.raises(TypeError):
        _make_observation_class().__mro__[1](np.array([1.0]))


# Origin: plan FT6
# muses: python/refractor/muses/muses_observation.py:212-218
def test_observation_optional_in_map_both_forms():
    Concrete = _make_observation_class()
    a = Concrete(np.array([1.0, 2.0]))
    b = Concrete(np.array([1.0, 2.0]), rf.StateMappingLog())
    assert a.mapped_state.value == pytest.approx([1.0, 2.0])
    # the coefficients are given in mapped space; the mapping acts on the state vector's values
    assert b.mapped_state.value == pytest.approx([1.0, 2.0])
    assert b.state_mapping.name == "log"


# Origin: plan FT6
# muses: python/refractor/muses/muses_observation.py:514 (AIRS/CRIS/TES: `np.array([])`), :845
def test_observation_with_empty_coefficient():
    o = _make_observation_class()(np.array([]))
    assert o.mapped_state.value.shape == (0,)
    assert o.num_channels == 2


# Origin: plan FT6, DR21 (the counter setter is deprecated for one release, then attach(obs, start))
# muses: python/refractor/muses/current_state.py:663-670
def test_observer_claimed_size_written_object_attached_restored():
    # muses' protocol (current_state.py:639-705): set the total size and the values first, then attach each
    # object at the offset it needs by writing the counter around add_observer
    Concrete = _make_observation_class()
    sv = rf.StateVector()
    assert sv.observer_claimed_size == 0 and len(sv.state) == 0
    sv.observer_claimed_size = 5
    sv.update_state(np.array([10.0, 11.0, 12.0, 13.0, 14.0]))
    assert sv.observer_claimed_size == 5
    late = Concrete(np.array([3.0]))
    first = Concrete(np.array([1.0, 2.0]))
    for obj, pstart in ((late, 4), (first, 0)):       # not in order of offset
        original_size = sv.observer_claimed_size
        try:
            sv.observer_claimed_size = pstart
            sv.add_observer(obj)
        finally:
            sv.observer_claimed_size = original_size
        assert obj.state_vector_start_index == pstart
        assert sv.observer_claimed_size == 5          # restored
    # attaching doesn't push values: the objects still hold their coefficients
    assert first.mapped_state.value == pytest.approx([1.0, 2.0])
    assert first.updated == 0
    # the counter is a plain number: it can be written to anything
    sv.observer_claimed_size = 11
    assert sv.observer_claimed_size == 11
    sv.observer_claimed_size = 5


# Origin: plan FT6, DR21 (derivatives seeded on attach: the line goes, muses: five copies of it)
# muses: python/refractor/muses/cost_function_creator.py:156, refractor_fm_object_creator.py:1064,
# muses_oss_fm_object_creator.py:482,650,743 (`fm_sv.update_state(fm_sv.state)` "Initialize jacobians")
def test_update_state_of_own_state_gives_attached_objects_their_jacobians():
    Concrete = _make_observation_class()
    sv = rf.StateVector()
    sv.observer_claimed_size = 3
    sv.update_state(np.array([7.0, 8.0, 9.0]))
    a = Concrete(np.array([1.0, 2.0]))
    b = Concrete(np.array([3.0]))
    for obj, pstart in ((a, 0), (b, 2)):
        sv.observer_claimed_size = pstart
        sv.add_observer(obj)
    sv.observer_claimed_size = 3
    # today nothing is seeded on attach: no values and no Jacobian until the next update
    assert a.mapped_state.jacobian.shape == (0, 0)
    assert a.updated == 0
    sv.update_state(sv.state)
    assert a.updated == 1 and b.updated == 1
    assert a.mapped_state.value == pytest.approx([7.0, 8.0])
    assert a.mapped_state.jacobian == pytest.approx(np.array([[1.0, 0, 0], [0, 1.0, 0]]))
    assert b.mapped_state.value == pytest.approx([9.0])
    assert b.mapped_state.jacobian == pytest.approx(np.array([[0, 0, 1.0]]))


# Origin: plan FD1, DR21. What the two protocols above become: attach() places the object, gives it its values and
# derivatives, and leaves the total size
def test_attach_in_place_of_the_counter_and_the_second_update():
    Concrete = _make_observation_class()
    sv = rf.StateVector()
    sv.observer_claimed_size = 3
    sv.update_state(np.array([7.0, 8.0, 9.0]))
    a = Concrete(np.array([1.0, 2.0]))
    b = Concrete(np.array([3.0]))
    for obj, pstart in ((b, 2), (a, 0)):
        sv.attach(obj, pstart)
        assert obj.state_vector_start_index == pstart
        assert sv.observer_claimed_size == 3
    assert a.mapped_state.value == pytest.approx([7.0, 8.0])
    assert a.mapped_state.jacobian == pytest.approx(np.array([[1.0, 0, 0], [0, 1.0, 0]]))
    assert b.mapped_state.value == pytest.approx([9.0])
    assert b.mapped_state.jacobian == pytest.approx(np.array([[0, 0, 1.0]]))


# Origin: plan FT6
# muses: python/refractor/muses/muses_observation.py:726 (`self.init(coeff, mp)`, "comes from the
# rf.SubStateVectorArray parent")
def test_observation_init_coeff_and_mapping_from_python_subclass():
    o = _make_observation_class()(np.array([1.0, 2.0]))
    o.update_coeff_and_mapping(np.array([3.0, 4.0]), rf.StateMappingLog())
    assert o.mapped_state.value == pytest.approx([3.0, 4.0])
    assert o.state_mapping.name == "log"


# Origin: plan FT6
# muses: python/refractor/muses/muses_observation.py:751 (notify_update: super, then clear a cache)
def test_notify_update_override_calls_super_and_is_called_from_cpp():
    o = _make_observation_class()(np.array([1.0, 2.0]))
    sv = rf.StateVector()
    sv.add_observer(o)
    sv.update_state(np.array([4.0, 5.0]))
    assert o.updated == 1
    assert o.mapped_state.value == pytest.approx([4.0, 5.0])


# Origin: plan FT6
# muses: python/refractor/muses/muses_observation.py:837,844,1041 (copy.deepcopy of a Python subclass of
# ObservationSvImpBase holding C++ objects)
def test_observation_deepcopy_and_pickle_hold_cpp_objects_and_own_getstate():
    o = _make_observation_class()(np.array([1.0, 2.0]))
    for c in (copy.deepcopy(o), pickle.loads(pickle.dumps(o))):
        assert type(c) is type(o)
        assert c is not o
        assert c.mapped_state.value == pytest.approx([1.0, 2.0])
        assert c.held_sd.data == pytest.approx([1.0, 2.0, 3.0])
        assert c.held_swin.range_array.value == pytest.approx(o.held_swin.range_array.value)
        assert c.held_mapping.name == "linear"
        # __getstate__ and __setstate__ of the subclass were used, outside and (SWIG) inside the copy
        assert c.existing_obs is None
        assert c.num_channels == 2
    assert o.existing_obs == "cache"


# Origin: plan FT6
# muses: python/refractor/muses/muses_observation.py:837 (deepcopy of an attached observation)
def test_observation_deepcopy_of_an_attached_observation():
    Concrete = _make_observation_class()
    o = Concrete(np.array([1.0, 2.0]))
    sv = rf.StateVector()
    sv.add_observer(o)
    sv.update_state(np.array([3.0, 4.0]))
    c = copy.deepcopy(o)
    assert c.mapped_state.value == pytest.approx([3.0, 4.0])
    assert c.mapped_state.jacobian == pytest.approx(o.mapped_state.jacobian)


# ---------------------------------------------------------------------------
# SpectralWindowRange and SpectralWindow


# Origin: plan FT6
# muses: python/refractor/muses/muses_spectral_window.py:171 (`swin = copy.deepcopy(spec_win)`), a plain
# SpectralWindowRange
def test_spectral_window_range_deepcopy():
    w = _swin()
    c = copy.deepcopy(w)
    assert type(c) is rf.SpectralWindowRange and c is not w
    assert c.range_array.value == pytest.approx(w.range_array.value)
    c.bad_sample_mask(np.array([True, False, False]), 0)
    assert list(c.apply(_sd(), 0).data) == pytest.approx([2.0])
    assert list(w.apply(_sd(), 0).data) == pytest.approx([1.0, 2.0])
    assert type(pickle.loads(pickle.dumps(w))) is rf.SpectralWindowRange


# Origin: plan FT6
# muses: python/refractor/muses/muses_spectral_window.py:171 (the plan's reading: a Python subclass of
# SpectralWindowRange). SpectralWindowRange isn't a director (spectral_window_range.i: no
# %feature("director"), `%pickle_serialization()`): a copy goes through boost serialization and comes back
# as the C++ class, with no Python class and no Python attributes. muses itself copies the plain class.
@pytest.mark.xfail(strict=True, reason="bug 88: deepcopy and pickle of a Python subclass of "
                   "SpectralWindowRange return a plain SpectralWindowRange (spectral_window_range.i:31, "
                   "%pickle_serialization on a class that is not a director)")
def test_spectral_window_range_python_subclass_deepcopy_keeps_subclass():
    class MySwin(rf.SpectralWindowRange):
        def __init__(self, a):
            super().__init__(a)
            self.tag = "mine"

    w = MySwin(_swin().range_array)
    c = copy.deepcopy(w)
    assert type(c) is MySwin and c.tag == "mine"


# Origin: plan FT6
# muses: python/refractor/muses/muses_spectral_window.py:26-250
class MusesSpectralWindowLike(rf.SpectralWindow):
    def __init__(self, spec_win):
        super().__init__()
        self.include_bad_sample = False
        self.full_band = False
        self._spec_win_with_bad_sample = spec_win
        self._spec_win = copy.deepcopy(spec_win)

    def _v_number_spectrometer(self):
        return self._spec_win.number_spectrometer

    def _v_spectral_bound(self):
        return self._spec_win.spectral_bound

    def desc(self):
        return "MusesSpectralWindowLike"

    def grid_indexes(self, grid, spec_index):
        if self.full_band:
            return list(range(grid.data.shape[0]))
        if self.include_bad_sample:
            return self._spec_win_with_bad_sample.grid_indexes(grid, spec_index)
        return self._spec_win.grid_indexes(grid, spec_index)


def _make_muses_spectral_window_class():
    return MusesSpectralWindowLike
# Origin: plan FT6
# muses: python/refractor/muses/muses_spectral_window.py:26,193-250 (all three virtuals implemented)
def test_spectral_window_subclass_called_from_cpp():
    w = _make_muses_spectral_window_class()(_swin())
    assert w.number_spectrometer == 1
    assert w.spectral_bound.lower_bound(0).value == pytest.approx(1.0)
    # apply() is C++ and calls the Python grid_indexes
    assert list(w.apply(_sd(), 0).data) == pytest.approx([1.0, 2.0])
    w.full_band = True
    assert list(w.apply(_sd(), 0).data) == pytest.approx([1.0, 2.0, 3.0])
    spec = w.apply(_spectrum([7.0, 8.0, 9.0]), 0)
    assert spec.spectral_range.data == pytest.approx([7.0, 8.0, 9.0])


# Origin: plan FT6
# muses: python/refractor/muses/muses_spectral_window.py:171 (wraps deep copies of a SpectralWindowRange)
def test_spectral_window_subclass_deepcopy_and_pickle():
    w = _make_muses_spectral_window_class()(_swin())
    w.full_band = True
    for c in (copy.deepcopy(w), pickle.loads(pickle.dumps(w))):
        assert type(c) is type(w) and c.full_band is True
        assert list(c.apply(_sd(), 0).data) == pytest.approx([1.0, 2.0, 3.0])
        c.full_band = False
        assert list(c.apply(_sd(), 0).data) == pytest.approx([1.0, 2.0])
    assert w.full_band is True


# ---------------------------------------------------------------------------
# RadiativeTransferImpBase


class MusesRtLike(rf.RadiativeTransferImpBase):
    # muses: python/refractor/muses/muses_radiative_transfer_vlidort.py:17-260,
    # muses_radiative_transfer_oss.py:21-240. Implemented: reflectance, clone, desc. stokes and
    # stokes_and_jacobian raise NotImplementedError; number_stokes and number_spectrometer aren't defined.
    def __init__(self, scale=1.0):
        super().__init__()  # no coefficients, as muses
        self.scale = scale
        self.held_mapping = rf.StateMappingLog()
        self.held_sd = _sd()
        self.calls = 0

    def clone(self):
        return MusesRtLike(self.scale)

    def reflectance(self, sd, sensor_index, skip_jacobian=False):
        self.calls += 1
        return rf.Spectrum(sd, rf.SpectralRange(np.full(sd.rows, self.scale), rf.Unit("sr^-1")))

    def stokes(self, sd, sensor_index):
        raise NotImplementedError()

    def stokes_and_jacobian(self, sd, sensor_index):
        raise NotImplementedError()

    def desc(self):
        return "MusesRtLike"


def _make_rt_class():
    return MusesRtLike
# Origin: plan FT6, DR11
# muses: python/refractor/muses/muses_radiative_transfer_vlidort.py:17 and muses_radiative_transfer_oss.py:21:
# pure virtuals number_stokes and number_spectrometer are left undefined; the object is constructed and used
# through reflectance; the undefined ones raise "pure virtual method called".
def test_rt_subclass_with_undefined_pure_virtuals_is_constructed_and_used():
    rt = _make_rt_class()(3.0)
    assert rt.reflectance(_sd(), 0).spectral_range.data == pytest.approx([3.0, 3.0, 3.0])
    assert rt.clone().scale == 3.0
    assert rt.desc() == "MusesRtLike"
    with pytest.raises(RuntimeError, match="pure virtual"):
        rt.number_spectrometer
    with pytest.raises(RuntimeError, match="pure virtual"):
        rt.number_stokes
    with pytest.raises(NotImplementedError):
        rt.stokes(_sd(), 0)


# Origin: plan FT6, DR11
# muses: muses_radiative_transfer_vlidort.py:17: used by StandardForwardModel (C++), which calls reflectance
def test_rt_subclass_called_from_cpp_standard_forward_model(lambertian_objects):
    fm0 = lambertian_objects.forward_model
    rt = _make_rt_class()(2.0)
    fm = rf.StandardForwardModel(fm0.instrument, _narrow_swin(fm0), rt, fm0.spectrum_sampling,
                                 fm0.spectrum_effect)
    fm.setup_grid()
    spec = fm.radiance(0)
    assert rt.calls > 0
    assert np.all(np.isfinite(spec.spectral_range.data))
    assert fm.radiative_transfer is rt


class Oss(MusesRtLike):
    def reflectance(self, sd, sensor_index, skip_jacobian=False, pointing_angle_surface=None):
        self.pas = pointing_angle_surface
        return super().reflectance(sd, sensor_index, skip_jacobian)


# Origin: plan FT6
# muses: python/refractor/muses/muses_radiative_transfer_oss.py:84 (`clone` is a deepcopy), :107-112 (an extra
# `pointing_angle_surface=` keyword on reflectance: "our function isn't a rf.RadiativeTransfer.reflectance")
def test_rt_subclass_deepcopy_pickle_and_extra_keyword():
    cls = _make_rt_class()
    rt = cls(4.0)
    for c in (copy.deepcopy(rt), pickle.loads(pickle.dumps(rt))):
        assert type(c) is cls and c.scale == 4.0
        assert c.held_mapping.name == "log"
        assert c.held_sd.data == pytest.approx([1.0, 2.0, 3.0])
        assert c.reflectance(_sd(), 0).spectral_range.data[0] == 4.0

    o = Oss(1.0)
    o.reflectance(_sd(), 0, pointing_angle_surface=5.0)
    assert o.pas == 5.0
    assert copy.deepcopy(o).pas == 5.0


# ---------------------------------------------------------------------------
# ForwardModel and its subclasses


class MusesFmLike(rf.ForwardModel):
    # muses: python/refractor/muses_py_fm/muses_forward_model.py:50,206; muses/compare_forward_model.py:17;
    # muses/forward_model_combine.py:38. _v_num_channels, spectral_domain and radiance are implemented;
    # setup_grid is a `pass` or a forward (DR13: stays a deprecated
    # no-op for one release).
    def __init__(self, scale=1.0):
        super().__init__()
        self.scale = scale
        self.held = rf.StateMappingLinear()

    def _v_num_channels(self):
        return 2

    def spectral_domain(self, sensor_index):
        return _sd(3, 10.0 * sensor_index)

    def radiance(self, sensor_index, skip_jacobian=False):
        return _spectrum(np.array([1.0, 2.0, 3.0]) * self.scale)

class WithSetupGrid(MusesFmLike):
    def __init__(self, scale=1.0):
        super().__init__(scale)
        self.setup_called = 0

    def setup_grid(self):
        self.setup_called += 1


def _make_fm_class():
    return MusesFmLike, WithSetupGrid
# Origin: plan FT6, DR13
# muses: python/refractor/muses_py_fm/muses_forward_model.py:167 (setup_grid is `pass`); the pure virtual
# setup_grid is left undefined
def test_forward_model_leaving_pure_virtuals_undefined_is_used_through_the_ones_defined():
    Fm, FmWithSetup = _make_fm_class()
    fm = Fm(2.0)
    # C++ (ForwardModel/StackedRadianceMixin) calling the Python functions
    assert fm.num_channels == 2
    assert fm.spectral_domain_all().data == pytest.approx([1, 2, 3, 11, 12, 13])
    assert fm.radiance_all().spectral_range.data == pytest.approx([2, 4, 6, 2, 4, 6])
    assert fm.radiance(1).spectral_range.data == pytest.approx([2, 4, 6])
    with pytest.raises(RuntimeError, match="pure virtual"):
        fm.setup_grid()
    f2 = FmWithSetup()
    f2.setup_grid()
    assert f2.setup_called == 1
    # the C++ class reaching it as a ForwardModel: MaxAPosterioriSqrtConstraint
    n = 2
    sv = rf.StateVector()
    obs = _make_observation_class()(np.array([1.0, 2.0]))
    sv.add_observer(obs)
    mp = rf.MaxAPosterioriSqrtConstraint([f2], [obs], sv, np.zeros(n), np.eye(n))
    assert mp.forward_model[0].num_channels == 2


# Origin: plan FT6, DR13
# muses: python/refractor/muses/refractor_fm_object_creator.py:269
# (`fm.notify_cost_function = types.MethodType(t, fm)`, a duck-typed hook CostFunction calls if it exists)
def test_method_assigned_onto_a_bound_instance(lambertian_objects):
    Fm, _ = _make_fm_class()
    calls = []

    def hook(self, cfunc):
        calls.append((self, cfunc))
        return "hooked"

    for fm in (Fm(), lambertian_objects.forward_model):   # a Python subclass and a C++ StandardForwardModel
        assert not hasattr(fm, "notify_cost_function")
        fm.notify_cost_function = types.MethodType(hook, fm)
        assert fm.notify_cost_function("cf") == "hooked"
        assert calls[-1] == (fm, "cf")
        assert "notify_cost_function" in fm.__dict__
        other = type(fm) is Fm and Fm() or None
        if other is not None:
            assert not hasattr(other, "notify_cost_function")   # per instance, not per class


class CostFunction(rf.NLLSMaxAPosteriori):
    def __init__(self, m):
        super().__init__(m)
        self.extra = "kept"

    def helper(self):
        return self.expected_parameter_size


# Origin: plan FT6, DR21 (the five `update_state(state)` lines go), DR13
# muses: python/refractor/muses/cost_function.py:110-118 (rf.MaxAPosterioriSqrtConstraint(fm_list, obs_list,
# fm_sv, xa, sqrt_constraint, mapping)), :19 (CostFunction(rf.NLLSMaxAPosteriori) overrides nothing)
def test_nlls_max_a_posteriori_subclass_adds_helpers_and_pickles():
    Fm, FmWithSetup = _make_fm_class()
    sv = rf.StateVector()
    obs = _make_observation_class()(np.array([1.0, 2.0]))
    sv.add_observer(obs)
    fm = FmWithSetup()
    n = 2
    mp = rf.MaxAPosterioriSqrtConstraint([fm], [obs], sv, np.array([1.0, 2.0]), np.eye(n))

    cf = CostFunction(mp)
    assert cf.helper() == 2
    assert cf.max_a_posteriori is not None
    cf.parameters = np.array([3.0, 4.0])
    assert cf.parameters == pytest.approx([3.0, 4.0])
    assert obs.mapped_state.value == pytest.approx([3.0, 4.0])
    assert pickle.loads(pickle.dumps(cf)).extra == "kept"


# ---------------------------------------------------------------------------
# Observers of the cost function and of the spectra


# Origin: plan FT6
# muses: python/refractor/muses_py_fm/uip_updater.py:20, muses_py_fm/muses_forward_model.py:33,
# muses/refractor_fm_object_creator.py:253 (a nested class); `add_observer_and_keep_reference` four times
def test_observer_of_max_a_posteriori_is_called_from_cpp_and_kept_by_reference():
    Fm, FmWithSetup = _make_fm_class()
    sv = rf.StateVector()
    obs = _make_observation_class()(np.array([1.0, 2.0]))
    sv.add_observer(obs)
    mp = rf.MaxAPosterioriSqrtConstraint([FmWithSetup()], [obs], sv, np.array([1.0, 2.0]), np.eye(2))
    seen = []

    class Updater(rf.ObserverMaxAPosterioriSqrtConstraint):
        def __init__(self, tag):
            super().__init__()
            self.tag = tag

        def notify_update(self, mstand):
            seen.append((self.tag, list(mstand.parameters)))

    mp.add_observer(Updater("weak"))
    mp.add_observer_and_keep_reference(Updater("strong"))
    keep = Updater("held")
    mp.add_observer(keep)
    gc.collect()
    mp.parameters = np.array([5.0, 6.0])
    tags = [t for t, _ in seen]
    assert "strong" in tags and "held" in tags
    assert all(p == [5.0, 6.0] for _, p in seen)


class CountingUpdater(rf.ObserverMaxAPosterioriSqrtConstraint):
    def __init__(self):
        super().__init__()
        self.n = 0

    def notify_update(self, m):
        self.n += 1


# Origin: plan FT6
# muses: python/refractor/muses_py_fm/*: `self.add_observer_and_keep_reference` survives a pickle
def test_observer_kept_by_reference_survives_deepcopy_of_the_cost_function_object():
    sv = rf.StateVector()
    obs = _make_observation_class()(np.array([1.0, 2.0]))
    sv.add_observer(obs)
    _, FmWithSetup = _make_fm_class()
    mp = rf.MaxAPosterioriSqrtConstraint([FmWithSetup()], [obs], sv, np.array([1.0, 2.0]), np.eye(2))

    mp.add_observer_and_keep_reference(CountingUpdater())
    c = copy.deepcopy(mp)
    assert type(c) is rf.MaxAPosterioriSqrtConstraint
    c.parameters = np.array([3.0, 3.0])


# Origin: plan FT6
# muses: python/refractor/muses_py_fm/..., old_py_retrieve_wrapper/muses_ray_info.py:14 (rf.ObserverStateVector)
def test_observer_state_vector_subclass_is_called_by_state_vector():
    class Watcher(rf.ObserverStateVector):
        def __init__(self):
            super().__init__()
            self.updates = []

        def notify_update(self, sv):
            self.updates.append(list(sv.state))

        def notify_add(self, sv):
            self.added = True

        def notify_remove(self, sv):
            self.removed = True

    sv = rf.StateVector()
    obs = _make_observation_class()(np.array([1.0, 2.0]))
    sv.add_observer(obs)
    w = Watcher()
    sv.add_observer_and_keep_reference(w)
    sv.update_state(np.array([5.0, 6.0]))
    assert w.updates == [[5.0, 6.0]]
    assert w.added is True


# Origin: plan FT6
# muses: python/refractor/muses/muses_altitude_pge.py:56-58 (rf.CacheInvalidatedObserver held, added to Pressure and Temperature)
def test_cache_invalidated_observer_held_and_added_to_pressure():
    p = rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0], 10)

    class Cio(rf.CacheInvalidatedObserver):
        pass

    plain = rf.CacheInvalidatedObserver()      # what muses makes: the C++ class itself
    sub = Cio()
    p.add_cache_invalidated_observer(plain)
    p.add_cache_invalidated_observer(sub)
    sv = rf.StateVector()
    sv.add_observer(p)
    sv.update_state(np.array([20.0]))
    assert sub.cache_valid is False
    assert p.pressure_grid(rf.Pressure.INCREASING_PRESSURE).value.value[:2] == pytest.approx([6.0, 12.0])
    p.remove_cache_invalidated_observer(plain)


# Origin: plan FT6
# bug 90: crash. `cache_valid` of a plain rf.CacheInvalidatedObserver() (the object muses makes and holds,
# muses/muses_altitude_pge.py:56) calls the protected _v_cache_valid_flag through the director of an object
# that isn't a Python subclass: Swig::DirectorMethodException, std::terminate, SIGABRT. Same mechanism as
# bug 57; the observer.i `%python_attribute` over a protected virtual. muses never reads it.
def test_cache_valid_of_a_plain_cache_invalidated_observer_aborts():
    r = _run("""
        import refractor.framework as rf
        rf.CacheInvalidatedObserver().cache_valid
        """)
    assert_crashed(r, "'self' is not a director")


# Origin: plan FT6
# muses: tests/unit/tropomi_fm_object_creator_test.py:80,89, omi_fm_object_creator_test.py:41,50,
# tests/end_to_end/retrieval_swir_test.py:55 (rf.ObserverPtrNamedSpectrum subclasses)
def test_observer_ptr_named_spectrum_subclass_is_called_by_forward_model(lambertian_objects):
    seen = []

    class SaveSpectrum(rf.ObserverPtrNamedSpectrum):
        def notify_update(self, named_spectrum):
            seen.append((named_spectrum.name, named_spectrum.spectral_range.data.shape[0]))

    fm0 = lambertian_objects.forward_model
    fm = rf.StandardForwardModel(fm0.instrument, _narrow_swin(fm0), MusesRtLike(2.0), fm0.spectrum_sampling,
                                 fm0.spectrum_effect)
    obs = SaveSpectrum()
    fm.add_observer_and_keep_reference(obs)
    fm.setup_grid()
    fm.radiance(0)
    names = [n for n, _ in seen]
    assert names[0] == "high_res_rt" and names[-1] == "convolved"
    assert all(n > 0 for _, n in seen)
    fm.remove_observer(obs)


# ---------------------------------------------------------------------------
# StateMapping


class StateMappingUpdateArrayLike(rf.StateMapping):
    # muses: python/refractor/muses/state_mapping_update_array.py:7. A stateful mapping: retrieval_state stores
    # what mapped_state later needs (a numpy copy: the ArrayAd argument is a reference to a C++ temporary).
    # `_v_name` is the dispatched name.
    def __init__(self, update_array):
        super().__init__()
        self.update_array = update_array
        self.initial_value = None

    def clone(self):
        return StateMappingUpdateArrayLike(self.update_array.copy())

    def _v_name(self):
        return "update array"

    def mapped_state(self, retrieval_values):
        if self.initial_value is None:
            raise RuntimeError("Initial state has not yet been initialized")
        res = rf.ArrayAd_double_1(retrieval_values.rows, retrieval_values.number_variable)
        for i in range(self.update_array.shape[0]):
            if self.update_array[i]:
                res[i] = retrieval_values[i]
            else:
                res[i] = rf.AutoDerivativeDouble(self.initial_value[i], retrieval_values[i].gradient)
        return res

    def retrieval_state(self, initial_value):
        self.initial_value = initial_value.value.copy()
        return initial_value

    def state_vector_name_index(self, retrieval_state_index):
        if retrieval_state_index < 0 or self.update_array[retrieval_state_index]:
            return retrieval_state_index
        return -999


def _make_state_mapping_class():
    return StateMappingUpdateArrayLike
# Origin: plan FT6, DR22
# muses: python/refractor/muses/state_mapping_update_array.py:7-60
def test_state_mapping_subclass_is_called_from_cpp_by_a_state_object():
    cls = _make_state_mapping_class()
    mp = cls(np.array([1, 0]))
    assert mp.name == "update array"
    g = _make_generic_state_class()(np.array([1.0, 2.0]), mp)    # init() calls retrieval_state on the mapping
    assert mp.initial_value == pytest.approx([1.0, 2.0])
    assert mp.state_vector_name_index(1) == -999
    # SubStateVectorArray (C++) applies the Python mapping when the state vector updates
    sv = rf.StateVector()
    sv.add_observer(g)
    sv.update_state(np.array([3.0, 4.0]))
    assert g.mapped_state.value == pytest.approx([3.0, 2.0])     # the element not in update_array stays put
    assert g.state_mapping.name == "update array"
    # C++ asks the mapping for the name index when naming the state vector elements
    assert len(list(sv.state_vector_name)) == 2
    for c in (copy.deepcopy(mp), pickle.loads(pickle.dumps(mp))):
        assert type(c) is cls and list(c.update_array) == [1, 0]
        assert c.initial_value == pytest.approx([1.0, 2.0])
    # a state holding a Python mapping is copied whole
    c = copy.deepcopy(g)
    assert type(c.state_mapping) is cls and c.state_mapping.initial_value == pytest.approx([1.0, 2.0])
    assert c.mapped_state.value == pytest.approx([3.0, 2.0])


# Origin: plan FT6, DR33, bug 34
# A Python override written under the property's name (`name`, where the base binds `_v_name`) is never called
# from C++ and shadows the property in Python: `.name` is a bound method, not a string. Bug 34 (fixed) was one
# instance (SpectrumEffectNone); the general case is DR33's, F5 step 5a.
@pytest.mark.xfail(strict=True, reason="DR33 (F5 step 5a): an override under the plain name `name` is not "
                   "dispatched; `.name` is a bound method")
def test_state_mapping_plain_name_override_is_called():
    class Plain(rf.StateMapping):
        def name(self):
            return "plain"

        def mapped_state(self, x):
            return x

        def retrieval_state(self, x):
            return x

        def state_vector_name_index(self, i):
            return i

    assert Plain().name == "plain"


# Origin: plan FT6, DR22 (the three classmethods move into framework, so this patch goes away)
# muses: python/refractor/muses/retrieval_array.py:186,207,234 (rf.StateMappingBasisMatrix.make_maps,
# from_x_subset, from_x_subset_exclude_gap, assigned as classmethods at import; framework has its own since FD2)
def test_classmethod_assigned_onto_a_bound_class(monkeypatch):
    def make_maps(cls, x):
        return (cls, x)

    def from_x_subset(cls, a, b):
        return cls(np.eye(2), np.eye(2))

    monkeypatch.setattr(rf.StateMappingBasisMatrix, "make_maps", classmethod(make_maps), raising=False)
    monkeypatch.setattr(rf.StateMappingBasisMatrix, "from_x_subset", classmethod(from_x_subset), raising=False)
    assert rf.StateMappingBasisMatrix.make_maps(7) == (rf.StateMappingBasisMatrix, 7)
    inst = rf.StateMappingBasisMatrix(np.eye(2), np.eye(2))
    assert inst.make_maps(8) == (rf.StateMappingBasisMatrix, 8)
    made = rf.StateMappingBasisMatrix.from_x_subset(1, 2)
    assert isinstance(made, rf.StateMappingBasisMatrix) and made.name == "basis matrix"
    # the patch is on the class, so a Python subclass sees it too
    class Sub(rf.StateMappingBasisMatrix):
        pass
    assert Sub.make_maps(9) == (Sub, 9)


# Origin: plan FT6
# muses: python/refractor/muses/retrieval_array.py:55-131 ("rf.StateMapping only works with ArrayAd_double_1", nine times)
# and `mp.name == "linear"` to tell mappings apart (current_state.py)
def test_mapping_names_and_array_ad_double_1_arguments():
    names = {rf.StateMappingLinear: "linear", rf.StateMappingLog: "log"}
    for cls, name in names.items():
        mp = cls()
        assert mp.name == name
        r = mp.mapped_state(rf.ArrayAd_double_1(np.array([1.0, 2.0])))
        assert isinstance(r, rf.ArrayAd_double_1)
    mp = rf.StateMappingAtIndexes(np.array([True, False, True]))
    assert mp.retrieval_state(rf.ArrayAd_double_1(np.array([1.0, 2.0, 3.0]))).value == pytest.approx([1.0, 3.0])
    cm = rf.StateMappingComposite([rf.StateMappingLinear(), rf.StateMappingLog()])
    assert isinstance(cm.name, str)
    with pytest.raises(TypeError):
        rf.StateMappingLinear().mapped_state(np.array([1.0, 2.0]))


# ---------------------------------------------------------------------------
# GenericStateImpBase


class EmisStateLike(rf.GenericStateImpBase):
    # muses: python/refractor/muses/emis_state.py:7, cloud_ext_state.py:7
    def __init__(self, emisv, mp=None):
        super().__init__()
        self.init(emisv, mp if mp is not None else rf.StateMappingLinear())
        self._sd = _sd()

    @property
    def emissivity(self):
        return self.mapped_state

    def desc(self):
        return "EmisState"

    def clone(self):
        return EmisStateLike(self.emissivity.value, self.state_mapping)

    def sub_state_identifier(self):
        return "emis_state"

    def state_vector_name_i(self, i):
        if i == -999:
            return "Placeholder, not used"
        mname = self.state_mapping.name
        if mname != "linear":
            return f"{mname} Emissivity Freq {i + 1}"
        return f"Emissivity Freq {i + 1}"


def _make_generic_state_class():
    return EmisStateLike
# Origin: plan FT6
# muses: python/refractor/muses/emis_state.py:7-45 (`self.init(emisv, mp)` from the subclass's constructor)
def test_generic_state_subclass_init_attach_and_names_from_cpp():
    g = _make_generic_state_class()(np.array([1.0, 2.0]))
    sv = rf.StateVector()
    sv.add_observer(g)
    # StateVector (C++) asks the Python state_vector_name_i
    assert list(sv.state_vector_name) == ["Emissivity Freq 1", "Emissivity Freq 2"]
    sv.update_state(np.array([3.0, 4.0]))
    assert g.emissivity.value == pytest.approx([3.0, 4.0])
    assert g.emissivity.jacobian == pytest.approx(np.eye(2))
    assert g.desc() == "EmisState"
    g2 = _make_generic_state_class()(np.array([1.0, 2.0]), rf.StateMappingLog())
    assert g2.state_vector_name_i(0) == "log Emissivity Freq 1"
    c = copy.deepcopy(g2)
    assert type(c) is type(g2) and c.emissivity.value == pytest.approx([1.0, 2.0])


# Origin: plan FT6, DR33 ("`sub_state_identifier` unchanged (undispatched, as under SWIG)")
# muses: python/refractor/muses/emis_state.py:39, cloud_ext_state.py (defined under the plain name). The base
# binds a property `sub_state_identifier` over `_v_sub_state_identifier`; a subclass's plain-name method is
# callable from Python and the C++ side keeps calling the base's default. DR33 leaves it so.
def test_sub_state_identifier_under_its_plain_name_on_a_python_subclass():
    cls = _make_generic_state_class()
    g = cls(np.array([1.0, 2.0]))
    assert g.sub_state_identifier() == "emis_state"
    assert isinstance(rf.GenericStateImpBase.sub_state_identifier, property)
    # undispatched: C++ (the _v_ function it calls) still gives the base's default
    assert g._v_sub_state_identifier() == "generic_state"
    # and the class is otherwise unaffected
    sv = rf.StateVector()
    sv.add_observer(g)
    sv.update_state(np.array([5.0, 6.0]))
    assert g.mapped_state.value == pytest.approx([5.0, 6.0])


# ---------------------------------------------------------------------------
# StackedRadianceMixin, SpectrumSampling, Altitude


class ObservationCombineLike(rf.StackedRadianceMixin):
    def __init__(self, obs_list):
        self.obs_list = obs_list
        super().__init__()

    def _v_num_channels(self):
        return len(self.obs_list)

    def spectral_domain(self, sensor_index):
        return self.obs_list[sensor_index].spectral_domain_all()

    def radiance(self, sensor_index, skip_jacobian=False):
        return self.obs_list[sensor_index].radiance_all()


# Origin: plan FT6
# muses: python/refractor/muses/forward_model_combine.py:12 (`self.obs_list = ...` set BEFORE super().__init__())
def test_stacked_radiance_mixin_subclass_attribute_before_super_init_and_cpp_callers():
    obs = _make_observation_class()(np.array([1.0, 2.0]))
    m = ObservationCombineLike([obs, obs])
    assert m.num_channels == 2
    assert m.spectral_domain_all().data.shape == (12,)
    assert m.radiance_all().spectral_range.data.shape == (12,)
    assert type(copy.deepcopy(m)) is ObservationCombineLike


class MusesSpectrumSamplingLike(rf.SpectrumSampling):
    def __init__(self, hres_spec):
        super().__init__()
        self.hres_spec = hres_spec
        self.calls = 0

    def spectral_domain(self, sensor_index, lowres_grid, edge_extension):
        self.calls += 1
        hres = self.hres_spec[sensor_index]
        return hres if hres is not None else lowres_grid

    def desc(self):
        return "MusesSpectrumSampling"


# Origin: plan FT6
# muses: python/refractor/muses/muses_spectrum_sampling.py:6 (one virtual: spectral_domain)
def test_spectrum_sampling_subclass_is_called_from_cpp(lambertian_objects):
    fm0 = lambertian_objects.forward_model
    n = fm0.spectrum_sampling.number_spectrometer
    s = MusesSpectrumSamplingLike([None] * n)
    assert s.desc() == "MusesSpectrumSampling"
    grid = rf.ForwardModelSpectralGrid(fm0.instrument, _narrow_swin(fm0), s)
    low = grid.low_resolution_grid(0)
    hi = grid.high_resolution_grid(0)
    assert s.calls > 0
    assert hi.data == pytest.approx(low.data)
    c = copy.deepcopy(s)
    assert type(c) is MusesSpectrumSamplingLike and c.hres_spec == [None] * n


class MusesAltitudeLike(rf.Altitude):
    def __init__(self, pressure):
        super().__init__()
        self.pressure = pressure
        self.cache_observer = rf.CacheInvalidatedObserver()
        self.pressure.add_cache_invalidated_observer(self.cache_observer)

    def altitude(self, p):
        return rf.AutoDerivativeWithUnitDouble(rf.AutoDerivativeDouble(1000.0 / p.value.value), rf.Unit("m"))

    def gravity(self, p):
        return rf.AutoDerivativeWithUnitDouble(rf.AutoDerivativeDouble(9.8), rf.Unit("m / s^2"))

    def clone(self):
        return MusesAltitudeLike(self.pressure)

    def desc(self):
        return "MusesAltitude"


# Origin: plan FT6
# muses: python/refractor/muses/muses_altitude_pge.py:17 (altitude, gravity, clone, desc; returns constants)
def test_altitude_subclass_is_called_from_cpp_and_holds_cache_observer(lambertian_objects):
    p = lambertian_objects.pressure

    a = MusesAltitudeLike(p)
    r = a.altitude(rf.AutoDerivativeWithUnitDouble(rf.AutoDerivativeDouble(500.0), rf.Unit("Pa")))
    assert r.value.value == pytest.approx(2.0)
    # altitude_grid is C++: it calls the Python altitude() for each level
    grid = a.altitude_grid(p, rf.Pressure.INCREASING_PRESSURE)
    assert grid.rows == p.number_level
    assert a.desc() == "MusesAltitude"
    assert a.clone().desc() == "MusesAltitude"
    c = copy.deepcopy(a)
    assert type(c) is MusesAltitudeLike


# ---------------------------------------------------------------------------
# StandardForwardModel, LinearInterpolateAutoDerivative


# Origin: plan FT6
# muses: python/refractor/muses/irk_forward_model.py:210 (inheritance used to add methods, no virtual overridden)
def test_standard_forward_model_subclass_adds_methods_without_overriding(lambertian_objects):
    fm0 = lambertian_objects.forward_model

    class IrkLike(rf.StandardForwardModel):
        def __init__(self, *args):
            super().__init__(*args)
            self.extra = "irk"

        def irk_method(self):
            return self.num_channels + 1

    rt = _make_rt_class()(1.0)
    fm = IrkLike(fm0.instrument, _narrow_swin(fm0), rt, fm0.spectrum_sampling, fm0.spectrum_effect)
    assert fm.irk_method() == fm0.num_channels + 1
    fm.setup_grid()
    assert np.all(np.isfinite(fm.radiance(0).spectral_range.data))
    assert rt.calls > 0


def _new_from_init(cls, *args):
    inst = cls.__new__(cls)
    inst.__init__(*args)
    return inst

class LinearInterpolate(rf.LinearInterpolateAutoDerivative):
    def __init__(self, x, y):
        self.x = x.copy()
        self.y = y.copy()
        x_ad = rf.vector_auto_derivative()
        y_ad = rf.vector_auto_derivative()
        for xv in self.x:
            x_ad.append(rf.AutoDerivativeDouble(float(xv)))
        for yv in self.y:
            y_ad.append(rf.AutoDerivativeDouble(float(yv)))
        super().__init__(x_ad, y_ad)

    def __reduce__(self):
        return (_new_from_init, (self.__class__, self.x, self.y))


# Origin: plan FT6
# muses: python/refractor/muses/muses_reflectance_observation.py:106-135 (numpy constructor + __reduce__;
# "is not something that can be pickled"; _new_from_init: `inst = cls.__new__(cls); inst.__init__(*args)`)
def test_linear_interpolate_auto_derivative_subclass_and_reduce():
    li = LinearInterpolate(np.array([1.0, 2.0, 3.0]), np.array([10.0, 20.0, 40.0]))
    assert li(rf.AutoDerivativeDouble(2.5)).value == pytest.approx(30.0)
    for c in (pickle.loads(pickle.dumps(li)), copy.deepcopy(li)):
        assert type(c) is LinearInterpolate
        assert c(rf.AutoDerivativeDouble(1.5)).value == pytest.approx(15.0)
    assert li.OUT_OF_RANGE_CLIP != li.OUT_OF_RANGE_ERROR


# ---------------------------------------------------------------------------
# AbsorberXSec: MusesOpticalDepth


# Origin: plan FT6, DR17
# muses: python/refractor/muses/muses_optical_depth.py:22-60 (a dummy XSecTableSimple to satisfy the base
# constructor; `rf.AbsorberXSec.__init__(self, absorber_vmr, pressure, temperature, altitude, xsec_tables)` after
# attributes are set; only optical_depth_each_layer and desc overridden)
def test_absorber_xsec_subclass_with_dummy_table_is_called_from_atmosphere(lambertian_objects):
    o = lambertian_objects
    a = o.atmosphere
    spec_grid = rf.ArrayWithUnit(np.array([1, 2]), "nm")
    xsec_values = rf.ArrayWithUnit(np.zeros((2, 1)), "cm^2")
    tables = [rf.XSecTableSimple(spec_grid, xsec_values, 0.0)]
    nlay = a.pressure.number_layer

    class MusesOpticalDepthLike(rf.AbsorberXSec):
        def __init__(self, pressure, temperature, altitude, absorber_vmr):
            self.marker = "set before the base constructor"
            tables_ = [rf.XSecTableSimple(spec_grid, xsec_values, 0.0)]
            rf.AbsorberXSec.__init__(self, absorber_vmr, pressure, temperature, altitude, tables_)
            self.calls = []

        def optical_depth_each_layer(self, wn, spec_index):
            self.calls.append((wn, spec_index))
            return rf.ArrayAd_double_2(np.full((nlay, 1), 0.01))

        def desc(self):
            return "MusesOpticalDepth"

    vmrs = [o.absorber.absorber_vmr(o.absorber.gas_name(0))]     # one gas, one dummy table
    absorber = MusesOpticalDepthLike(a.pressure, a.temperature, a.altitude_obj, vmrs)
    assert absorber.marker.startswith("set before")
    od = absorber.optical_depth_each_layer(5000.0, 0)
    assert od.value.shape == (nlay, 1)
    assert absorber.desc() == "MusesOpticalDepth"
    # the C++ AtmosphereStandard calls the Python optical_depth_each_layer
    atm = rf.AtmosphereStandard(absorber, a.pressure, a.temperature, a.rayleigh, a.relative_humidity,
                                a.ground, a.altitude_obj, rf.DefaultConstant())
    absorber.calls.clear()
    atm.optical_depth_wrt_rt(5000.0, 0)
    assert absorber.calls and absorber.calls[0][1] == 0


# ---------------------------------------------------------------------------
# RamanSiorisEffect: MusesRaman


# Origin: plan FT6
# muses: python/refractor/muses/muses_raman.py:29-77 (extra constructor arguments saved after the base
# constructor; apply_effect overridden, calling the protected `apply_raman_effect(spec, temp_layers, albedo)`)
def test_raman_subclass_calls_protected_apply_raman_effect_and_init(lambertian_objects):
    o = lambertian_objects
    a = o.atmosphere
    solar_model = o.forward_model.spectrum_effect[0][0]
    constant = rf.DefaultConstant()
    absorber = rf.AbsorberAbsco(rf.vector_absorber_vmr(), a.pressure, a.temperature,
                                a.altitude_obj, rf.vector_gas_absorption(), constant)
    atm = rf.AtmosphereStandard(absorber, a.pressure, a.temperature, a.rayleigh,
                                a.relative_humidity, a.ground, a.altitude_obj, constant)
    l1b = o.level_1b
    sd = rf.SpectralDomain(np.arange(756.0, 784.0), rf.Unit("nm"))
    padded = sd.add_padding(rf.DoubleWithUnit(0.1 * 27, "nm"))
    grid = rf.ForwardModelSpectralGrid(o.instrument, o.spectral_window, o.spectrum_sampling)
    levels = a.temperature.temperature_grid(a.pressure).value.value
    temps = 0.5 * (levels[1:] + levels[:-1])        # one per layer

    class MusesRamanLike(rf.RamanSiorisEffect):
        def __init__(self, ray_info, *args):
            super().__init__(*args)
            self.ray_info = ray_info
            self.applied = 0

        def apply_effect(self, spec, fm_grid):
            self.applied += 1
            self.apply_raman_effect(spec, temps, 0.3)

        def desc(self):
            return "MusesRaman"

    eff = MusesRamanLike("ray", padded, 1.9, 0, l1b.solar_zenith(0), l1b.sounding_zenith(0),
                         l1b.relative_azimuth(0), atm, solar_model, rf.StateMappingLinear())
    spec = rf.Spectrum(sd, rf.SpectralRange(np.ones(sd.rows), rf.Unit("sr^-1")))
    eff.apply_effect(spec, grid)
    assert eff.applied == 1
    assert np.all(np.isfinite(spec.spectral_range.data))
    assert not np.all(spec.spectral_range.data == 1.0)     # the Raman effect changed the spectrum
    assert eff.ray_info == "ray" and eff.desc() == "MusesRaman"
    # `init(coeff, map)` is callable from the Python subclass too (muses calls it on observations and states)
    eff.init(np.array([2.2]), rf.StateMappingLinear())
    assert eff.mapped_state.value == pytest.approx([2.2])


# ---------------------------------------------------------------------------
# Level1b with a Python mixin as a second base; Absco


class Level1File:
    def __init__(self, filename, along):
        self.filename = filename
        self.along = along

    def number_channel(self):
        return 2

class RadianceFile(rf.Level1bSampleCoefficient, Level1File):
    def __init__(self, filename, along):
        rf.Level1bSampleCoefficient.__init__(self)
        Level1File.__init__(self, filename, along)

    def number_spectrometer(self):
        return self.number_channel()

    def number_sample(self, chan_index):
        return 3

    def latitude(self, chan_index):
        return rf.DoubleWithUnit(10.0, "deg")

    def longitude(self, chan_index):
        return rf.DoubleWithUnit(20.0, "deg")

    def sounding_zenith(self, chan_index):
        return rf.DoubleWithUnit(30.0, "deg")

    def solar_zenith(self, chan_index):
        return rf.DoubleWithUnit(40.0, "deg")


class Mixin2(_Mixin, rf.GenericStateImpBase):    # the mixin first
    def __init__(self, v):
        _Mixin.__init__(self, "first")
        rf.GenericStateImpBase.__init__(self)
        self.init(v, rf.StateMappingLinear())

    def desc(self):
        return "M2"

    def clone(self):
        return Mixin2(self.mapped_state.value)

    def sub_state_identifier(self):
        return "m2"

    def state_vector_name_i(self, i):
        return f"m2 {i}"


# Origin: plan FT6
# muses: python/refractor/omi/level1.py:208 (`class OmiLevel1RadianceFile(rf.Level1bSampleCoefficient,
# OmiLevel1File)`, "This call is essential so the class gets connected to its director class")
def test_python_mixin_as_second_base_with_pickle_and_deepcopy():
    f = RadianceFile("a.nc", 7)
    assert isinstance(f, rf.Level1b) and isinstance(f, Level1File)
    assert f.number_channel() == 2 and f.filename == "a.nc"
    # C++ calling the Python virtuals through the base
    assert f.number_spectrometer() == 2
    assert f.latitude(0).value == 10.0
    for c in (copy.deepcopy(f), pickle.loads(pickle.dumps(f))):
        assert type(c) is RadianceFile
        assert (c.filename, c.along) == ("a.nc", 7)
        assert c.number_spectrometer() == 2

    m = Mixin2(np.array([1.0]))
    assert m.from_mixin() == "mixin first"
    sv = rf.StateVector()
    sv.add_observer(m)
    assert list(sv.state_vector_name) == ["m2 0"]
    c = copy.deepcopy(m)
    assert type(c) is Mixin2 and c.from_mixin() == "mixin first"
    assert type(pickle.loads(pickle.dumps(m))) is Mixin2


# Origin: plan FT6
# muses: tests/refwrapper_lite/absco_files.py:52 (class AbscoStub(rf.Absco): table_scale, broadener_vmr_grid and
# the `_v_` forms of the attributes)
def test_absco_subclass_with_v_property_overrides():
    class AbscoStubLike(rf.Absco):
        def __init__(self):
            super().__init__()

        def table_scale(self, wn):
            return 2.0

        def broadener_vmr_grid(self, broadener_index):
            return np.array([0.0, 1.0])

        def _v_pressure_grid(self):
            return np.array([1.0, 10.0, 100.0])

        def _v_temperature_grid(self):
            return np.array([[200.0, 250.0], [210.0, 260.0], [220.0, 270.0]])

        def _v_number_broadener(self):
            return 1

        def have_data(self, wn):
            return True

        def is_float(self):
            return False

    a = AbscoStubLike()
    assert a.table_scale(1.0) == 2.0
    # _v_ overrides are what C++ calls; the property is the C++ attribute reading through it
    assert a.pressure_grid == pytest.approx([1.0, 10.0, 100.0])
    assert a.temperature_grid.shape == (3, 2)
    assert a.number_broadener == 1
    assert a.number_layer == 3          # C++ default built on pressure_grid
    assert a.number_temperature == 2
    assert a.have_data(1.0) is True


# Origin: plan FT6
# muses: _v_ overrides of attributes, e.g. muses_observation.py `_v_num_channels`, muses_spectral_window.py:193,196,
# state_mapping_update_array.py `_v_name`: the property reads through the C++ virtual
def test_v_overrides_are_what_the_property_returns_and_cpp_calls():
    class Sw(rf.SpectralWindow):
        def _v_number_spectrometer(self):
            return 4

        def _v_spectral_bound(self):
            return _swin().spectral_bound

        def grid_indexes(self, grid, spec_index):
            return [0]

    s = Sw()
    assert s.number_spectrometer == 4
    assert s._v_number_spectrometer() == 4
    # an override under the property's own name is not dispatched: bug 34 (see test_state_mapping_plain_name_override_is_called)


# ---------------------------------------------------------------------------
# None where C++ accepts a null, value types and enums


# Origin: plan FT6, DR32 (`None` only where C++ accepts a null: this stays; bug 33 is the crash on the others)
# muses: python/refractor/muses/refractor_fm_object_creator.py:241, omi/omi_fm_object_creator.py:273
# (`rf.SolarReferenceSpectrum(sol_rad, None)`: no Doppler shift)
def test_none_for_a_pointer_where_cpp_accepts_null():
    spec = _spectrum([1.0, 2.0, 3.0])
    a = rf.SolarReferenceSpectrum(spec, None)
    b = rf.SolarReferenceSpectrum(spec)
    assert a.doppler_shift() is None and b.doppler_shift() is None
    assert type(copy.deepcopy(a)) is rf.SolarReferenceSpectrum


# ---------------------------------------------------------------------------
# value types and enums


# Origin: plan FT6
# muses: python/refractor/muses/muses_optical_depth.py:49, many (`rf.ArrayWithUnit(np.array([1, 2]), "nm")`: the
# factory returns the per-rank class)
@pytest.mark.parametrize("shape,cls", [((2,), "ArrayWithUnit_double_1"), ((2, 2), "ArrayWithUnit_double_2"),
                                       ((2, 2, 2), "ArrayWithUnit_double_3"), ((2, 2, 2, 2), "ArrayWithUnit_double_4")])
def test_array_with_unit_factory_returns_the_per_rank_class(shape, cls):
    a = rf.ArrayWithUnit(np.ones(shape), "nm")
    assert type(a) is getattr(rf, cls)
    assert a.units.name == "nm"
    # int data and a Unit object
    assert type(rf.ArrayWithUnit(np.ones(shape, dtype=int), rf.Unit("nm"))) is getattr(rf, cls)
    assert a.value.shape == shape


# Origin: plan FT6, DR28 (real enums; values also on the class and equal to their `int`)
# muses: 25 uses of `rf.Pressure.DECREASING_PRESSURE` / `INCREASING_PRESSURE`, `rf.PCABinning.UVVSWIR_V4`
# (refractor_fm_object_creator.py), 28 lines in 13 files
def test_class_level_enum_constants_compare_with_int():
    assert rf.Pressure.INCREASING_PRESSURE == 0
    assert rf.Pressure.DECREASING_PRESSURE == 1
    assert isinstance(rf.Pressure.DECREASING_PRESSURE, int)
    assert rf.PCABinning.UVVSWIR_V4 == 4
    assert rf.PCABinning.UVVSWIR_V3 == 3
    p = rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0], 10)
    inc = p.pressure_grid(rf.Pressure.INCREASING_PRESSURE).value.value
    dec = p.pressure_grid(rf.Pressure.DECREASING_PRESSURE).value.value
    assert inc == pytest.approx(dec[::-1])
    assert inc[0] < inc[-1]


# Origin: plan FT6, DR4 (the setter went: IdentityIls takes the extension's units in its constructor)
# muses: tests/refwrapper_lite/simulation.py:396 (`ils.high_res_extension(rf.DoubleWithUnit(0, grid_units))`)
def test_identity_ils_extension_units():
    sg = rf.SampleGridSpectralDomain(rf.SpectralDomain(np.arange(1.0, 5.0), rf.Unit("nm")), "BAND1")
    ext = rf.IdentityIls(sg).high_res_extension()
    assert ext.value == 0.0
    assert ext.units.name == "nm"
    ils = rf.IdentityIls(sg, rf.Unit("cm^-1"))
    ext = ils.high_res_extension()
    assert ext.value == 0.0
    assert ext.units.name == "cm^-1"
    with pytest.raises(TypeError):
        ils.high_res_extension(rf.DoubleWithUnit(0, "nm"))
    inst = rf.IlsInstrument([ils])
    assert inst.number_spectrometer() == 1


# ---------------------------------------------------------------------------
# LIDORT flags


# Origin: plan FT6, DR32 (the RT constructors get keywords; the generated accessors are part of the contract, §6.6)
# muses: python/refractor/muses/refractor_fm_object_creator.py:946-952 and 996-1002 (seven flags each, through
# `rt.lidort.rt_driver.lidort_interface.lidort_modin.mbool()` on a PCARt and `lidort_rt.rt_driver...` on a LidortRt)
FLAGS = ["ts_do_focorr", "ts_do_focorr_nadir", "ts_do_focorr_outgoing", "ts_do_rayleigh_only",
         "ts_do_double_convtest", "ts_do_deltam_scaling"]


def _flag_chain_roundtrip(rt_driver):
    mbool = rt_driver.lidort_interface.lidort_modin.mbool()
    original = {f: getattr(mbool, f)() for f in FLAGS}
    for f in FLAGS:
        getattr(rt_driver.lidort_interface.lidort_modin.mbool(), f)(not original[f])
    # a fresh walk down the chain sees what was written
    for f in FLAGS:
        assert getattr(rt_driver.lidort_interface.lidort_modin.mbool(), f)() == (not original[f])
    for f in FLAGS:
        getattr(rt_driver.lidort_interface.lidort_modin.mbool(), f)(original[f])
        assert getattr(rt_driver.lidort_interface.lidort_modin.mbool(), f)() == original[f]


@require_serialize
def test_lidort_flag_chain_on_lidort_rt(lambertian_objects):
    atm = lambertian_objects.atmosphere
    stokes = lambertian_objects.rt.low_stream_radiative_transfer.stokes_coefficient
    n = atm.number_spectrometer
    rt = rf.LidortRt(atm, stokes, np.full(n, 45.0), np.full(n, 2.0), np.full(n, 10.0), False, 8, 16, False)
    _flag_chain_roundtrip(rt.rt_driver)
    assert isinstance(rt.rt_driver.lidort_interface.lidort_modin.mbool().ts_do_focorr(), bool)


@require_serialize
def test_lidort_flag_chain_through_pca_rt_dot_lidort(lambertian_objects):
    atm = lambertian_objects.atmosphere
    stokes = lambertian_objects.rt.low_stream_radiative_transfer.stokes_coefficient
    n = atm.number_spectrometer
    rt = rf.PCARt(atm, "O2", rf.PCABinning.UVVSWIR_V3, 5, 2, stokes, np.full(n, 45.0), np.full(n, 2.0),
                  np.full(n, 10.0), 4, 4)
    _flag_chain_roundtrip(rt.lidort.rt_driver)


# ---------------------------------------------------------------------------
# PythonFpLogger


# Origin: plan FT6, F5 (the lifetime of PythonFpLogger at exit is a probe for FB)
# muses: python/refractor/muses/refractor_retrieve.py:159 (`rf.PythonFpLogger.turn_on_logger(logger)`), :178-188
# (turned off after each target because of "a weird seg fault on exit")
def test_python_fp_logger_on_and_interpreter_exits_cleanly():
    code = """
        import logging
        import refractor.framework as rf
        class Collect:
            def __init__(self):
                self.messages = []
            def __getattr__(self, name):
                def f(msg):
                    self.messages.append((name, msg))
                return f
        c = Collect()
        rf.PythonFpLogger.turn_on_logger(c)
        rf.PythonFpLogger.turn_on_logger(logging.getLogger("downstream"))   # replacing it is allowed
        print("on")
        """
    for _ in range(3):
        r = _run(code)
        assert r.returncode == 0, r.stderr
        assert r.stdout.strip() == "on"


# Origin: plan FT6
# muses: python/refractor/muses/refractor_retrieve.py:186 (`rf.PythonFpLogger.turn_off_logger()`)
def test_python_fp_logger_turn_off_in_process():
    class Collect:
        def __getattr__(self, name):
            return lambda msg: None
    rf.PythonFpLogger.turn_on_logger(Collect())
    rf.PythonFpLogger.turn_off_logger()
    rf.PythonFpLogger.turn_off_logger()   # twice is harmless


# Origin: plan FT6
# bug 89: crash. A protected function of a director class called on an object that is not a Python
# subclass (here the C++ RamanSiorisEffect made by rf.RamanSiorisEffect(...) directly) throws
# Swig::DirectorMethodException where nothing can catch it and the process aborts (std::terminate): "'self' is
# not a director". Same mechanism as bug 57 (a protected %python_attribute); raman_sioris.i:73 declares
# `apply_raman_effect` under `protected:`. muses calls it only from its own subclass, so this isn't a muses
# pattern, only the edge of one.
def test_protected_apply_raman_effect_on_a_non_python_object_aborts():
    r = _run("""
        import sys
        sys.path.insert(0, %r)
        import numpy as np
        import refractor.framework as rf
        from test_support import *
        o = rf.read_shelve(serialized_test_data_dir + "lambertian_example_config.bin.gz")
        a = o.atmosphere
        constant = rf.DefaultConstant()
        absorber = rf.AbsorberAbsco(rf.vector_absorber_vmr(), a.pressure, a.temperature, a.altitude_obj,
                                    rf.vector_gas_absorption(), constant)
        atm = rf.AtmosphereStandard(absorber, a.pressure, a.temperature, a.rayleigh, a.relative_humidity,
                                    a.ground, a.altitude_obj, constant)
        l1b = o.level_1b
        sd = rf.SpectralDomain(np.arange(756.0, 784.0), rf.Unit("nm"))
        padded = sd.add_padding(rf.DoubleWithUnit(0.1 * 27, "nm"))
        plain = rf.RamanSiorisEffect(padded, 1.9, 0, l1b.solar_zenith(0), l1b.sounding_zenith(0),
                                     l1b.relative_azimuth(0), atm, o.forward_model.spectrum_effect[0][0])
        spec = rf.Spectrum(sd, rf.SpectralRange(np.ones(sd.rows), rf.Unit("sr^-1")))
        plain.apply_raman_effect(spec, np.full(a.pressure.number_layer, 250.0), 0.3)
        """ % HERE)
    assert_crashed(r, "'self' is not a director")
