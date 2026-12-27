# Tests of the std::vector templates the SWIG wrapper instantiates (plan
# FT3(h)): each vector_* type of the module built from a list, indexed,
# sliced, mutated, copied, iterated, passed to C++ and returned.
#
# The vector types come from the module (dir(rf)), so one added to the .i
# files without a line in SPEC below fails test_every_vector_has_a_spec; the
# .i files' %template(vector_*) lines are checked against the module too.
import os
import subprocess
import sys
import textwrap

import numpy as np
import pytest
from refractor import framework as rf
from test_support import *
from test_support import swig_class_table as sct
from test_support import swig_smoke_table as sst
from test_support.crash_support import assert_crashed, skip_unless_c_asserts

HERE = os.path.dirname(os.path.abspath(__file__))
VECTORS = sorted(n for n in dir(rf) if n.startswith("vector_"))


def ad(i):
    return rf.AutoDerivativeDouble(float(i), np.array([1.0, 0.0]))


@pytest.fixture(scope="module", autouse=True)
def _release_shared_ctx():
    """The fixtures' objects the shared Ctx holds (gigabytes) are dropped when
    this module's tests are done, not at the end of the session"""
    yield
    sst.release_shared_ctx()


def built(name):
    """a new instance of a class of the smoke test's table"""
    return lambda i: sst.shared_ctx().build(name)


# vector name -> (kind, element maker taking an index, how to compare two
# elements). kind is
#   "prim": a number or a string, converted by SWIG
#   "value": a wrapped class held by value in the vector
#   "shared": a boost::shared_ptr to a wrapped (base) class
SPEC = {
    "vector_double": ("prim", lambda i: 1.5 + i, None),
    "vector_float": ("prim", lambda i: 1.5 + i, None),
    "vector_int": ("prim", lambda i: i + 1, None),
    "vector_short_int": ("prim", lambda i: i + 1, None),
    "vector_unsigned_char": ("prim", lambda i: i + 1, None),
    "vector_string": ("prim", lambda i: "s%d" % i, None),
    "vector_auto_derivative": ("value", ad, lambda a, b: a.value == b.value),
    "vector_double_with_unit": ("value", lambda i: rf.DoubleWithUnit(1.0 + i, "m"), lambda a, b: a.value == b.value),
    "vector_SpectralDomain": ("value", lambda i: rf.SpectralDomain(np.linspace(1.0, 2.0, 5) + i, rf.Unit("cm^-1")),
                              lambda a, b: np.array_equal(a.data, b.data)),
    "vector_SpectralRange": ("value", lambda i: rf.SpectralRange(np.linspace(1.0, 2.0, 5) + i, rf.Unit("cm^-1")),
                             lambda a, b: np.array_equal(a.data, b.data)),
    "vector_ArrayAd_double_1": ("value", lambda i: rf.ArrayAd_double_1(np.ones(3) * i), lambda a, b: np.array_equal(a.value, b.value)),
    "vector_ArrayAd_double_2": ("value", lambda i: rf.ArrayAd_double_2(np.ones((2, 2)) * i), lambda a, b: np.array_equal(a.value, b.value)),
    "vector_ArrayAd_double_3": ("value", lambda i: rf.ArrayAd_double_3(np.ones((2, 2, 2)) * i), lambda a, b: np.array_equal(a.value, b.value)),
    "vector_ArrayAd_double_4": ("value", lambda i: rf.ArrayAd_double_4(np.ones((2, 2, 2, 2)) * i), lambda a, b: np.array_equal(a.value, b.value)),
    "vector_Time": ("value", lambda i: rf.Time.parse_time("2006-09-14T12:27:2%d.000100Z" % i), None),
    "vector_absco": ("shared", built("AbscoAer"), None),
    "vector_absorber_vmr": ("shared", built("AbsorberVmrLevel"), None),
    "vector_aerosol_extinction": ("shared", built("AerosolExtinctionLevel"), None),
    "vector_aerosol_property": ("shared", built("AerosolPropertyHdf"), None),
    "vector_altitude": ("shared", built("AltitudeHydrostatic"), None),
    "vector_gas_absorption": ("shared", built("AbscoAer"), None),
    "vector_level1b": ("shared", built("ExampleLevel1b"), None),
    "vector_named_spectrum": ("shared", built("NamedSpectrum"), None),
    "vector_optical_properties_lsi": ("shared", built("OpticalPropertiesLsi"), None),
    "vector_optical_properties_pca": ("shared", built("OpticalPropertiesPca"), None),
    "vector_optical_properties_wrt_input": ("shared", built("OpticalPropertiesWrtInput"), None),
    "vector_optical_properties_wrt_rt": ("shared", built("OpticalPropertiesWrtRt"), None),
    "vector_sample_grid": ("shared", built("SampleGridSpectralDomain"), None),
    "vector_solar_model": ("shared", built("SolarAbsorptionAndContinuum"), None),
    "vector_spectrum": ("value", built("Spectrum"), lambda a, b: str(a) == str(b)),
    "vector_spectrum_effect": ("shared", built("Cloud3dEffect"), None),
    "vector_xsec_table": ("shared", built("XSecTableSimple"), None),
    "vector_GenericObject": ("shared", built("GenericObject"), None),
    "vector_vector_spectrum_effect": ("vector", lambda i: rf.vector_spectrum_effect(), None),
}

# Known failures, vector name -> reason. Each is a strict xfail in the tests
# named in the key (test name -> {vector: reason})
BUG_TIME = ("bug 69: this vector type is unusable, every method raises TypeError 'argument 1 of type "
            "std::vector<...> const *' (fp_time.i:263, level_1b_info.i:12, optical_properties_{lsi,pca,wrt_input,wrt_rt}.i)")
BUG_SPECTRUM = ("bug 76: vector_spectrum.push_back(Spectrum) raises TypeError: the vector holds Spectrum by value "
                "(spectrum.i) and the Python Spectrum is wrapped as a shared_ptr, so no element can be added from Python")
BUG_RAW_ITER = ("bug 71: iterating a vector of this value class gives raw SwigPyObject objects, not the proxy class "
                "that indexing gives")
BUG_SLICE = ("bug 74: a slice starting at or after the end returns the whole vector, not an empty one")
BUG_LIST_CTOR = ("bug 70: a Python list is not converted to a std::vector of a wrapped value class "
                 "(no sequence constructor and no list argument)")
KNOWN = {
    "from_list": {
        "vector_ArrayAd_double_1": BUG_LIST_CTOR, "vector_ArrayAd_double_2": BUG_LIST_CTOR,
        "vector_ArrayAd_double_3": BUG_LIST_CTOR, "vector_ArrayAd_double_4": BUG_LIST_CTOR,
        "vector_auto_derivative": BUG_LIST_CTOR, "vector_double_with_unit": BUG_LIST_CTOR,
        "vector_Time": BUG_TIME, "vector_spectrum": BUG_LIST_CTOR,
    },
    "iterate": {n: BUG_RAW_ITER for n in ["vector_ArrayAd_double_1", "vector_ArrayAd_double_2", "vector_ArrayAd_double_3", "vector_ArrayAd_double_4",
                                         "vector_auto_derivative", "vector_double_with_unit", "vector_spectrum"]},
    "index": {"vector_spectrum": BUG_SPECTRUM}, "slice": {"vector_spectrum": BUG_SPECTRUM}, "pop": {"vector_spectrum": BUG_SPECTRUM},
    "slice_beyond": {"vector_spectrum": BUG_SPECTRUM},
    "all": {n: BUG_TIME for n in ["vector_Time", "vector_level1b", "vector_optical_properties_lsi", "vector_optical_properties_pca",
                                  "vector_optical_properties_wrt_input", "vector_optical_properties_wrt_rt"]},
}


def _params(test):
    res = []
    for n in VECTORS:
        marks = []
        reason = KNOWN.get(test, {}).get(n) or KNOWN["all"].get(n)
        if reason:
            marks.append(pytest.mark.xfail(strict=True, reason=reason))
        res.append(pytest.param(n, marks=marks, id=n))
    return res


def make_vector(name, n=2, from_list=False):
    kind, maker, _ = SPEC[name]
    els = [maker(i) for i in range(n)]
    cls = getattr(rf, name)
    if from_list:
        return cls(els), els
    v = cls()
    if kind == "shared" and n:
        # push_back of a derived instance aborts, bug 73, so a list
        v = cls(els)
        return v, els
    for e in els:
        v.push_back(e)
    return v, els


def expected(name, els):
    """What the elements should be after a vector has been changed. A value
    class is made again: the elements pushed in must not be the ones compared
    (bug 75 changes them)."""
    kind, maker, _ = SPEC[name]
    if kind in ("prim", "value"):
        return [maker(i) for i in range(len(els))]
    return els


def same(name, a, b):
    kind, _, cmp = SPEC[name]
    if cmp is not None:
        return cmp(a, b)
    if kind == "shared":
        return a.is_same_ptr(b)
    if kind == "vector":
        return len(a) == len(b)
    return a == b


# Origin: plan FT3(h)
def test_every_vector_has_a_spec():
    assert sorted(SPEC) == VECTORS


# The .i files' %template(vector_*) lines (the generator reads them) against
# the module. bug 58: six are not exported by refractor.framework
# (their modules' __all__ lists only the class), they are in
# refractor.framework_swig.<module>.
# Origin: plan FT3(h)
@pytest.mark.xfail(strict=True, reason="bug 58: six vector_* templates are in the .i files but not exported by refractor.framework")
def test_every_template_of_the_i_files_is_exported():
    missing = sorted(n for n in sct.swig_vector_templates() if n not in VECTORS)
    assert not missing, missing


# Origin: plan FT3(h)
def test_templates_of_the_i_files_are_in_the_swig_modules():
    import importlib
    import pkgutil

    import refractor.framework_swig as swig_pkg

    names = set()
    for m in pkgutil.iter_modules(swig_pkg.__path__):
        if m.name.startswith("_"):
            continue
        mod = importlib.import_module("refractor.framework_swig." + m.name)
        names.update(n for n in dir(mod) if n.startswith("vector_"))
    assert sorted(set(sct.swig_vector_templates()) - names) == []
    assert sorted(set(VECTORS) - names) == []


# Origin: plan FT3(h)
@pytest.mark.parametrize("name", _params("empty"))
def test_empty(name):
    v = getattr(rf, name)()
    assert len(v) == 0
    assert not v
    assert list(v) == []
    with pytest.raises(IndexError):
        v[0]
    with pytest.raises(IndexError):
        v[-1]


# Origin: plan FT3(h)
@pytest.mark.parametrize("name", _params("from_list"))
def test_from_list(name):
    v, els = make_vector(name, 2, from_list=True)
    assert len(v) == 2
    assert same(name, v[0], els[0])
    assert same(name, v[1], els[1])


# Origin: plan FT3(h)
@pytest.mark.parametrize("name", _params("index"))
def test_index_and_negative_index(name):
    v, els = make_vector(name, 3)
    assert len(v) == 3
    assert bool(v)
    assert same(name, v[0], els[0])
    assert same(name, v[2], els[2])
    assert same(name, v[-1], els[2])
    assert same(name, v[-3], els[0])
    for bad in (3, -4):
        with pytest.raises(IndexError):
            v[bad]


# bug 71 would be: iteration of a vector of a value class gives the raw SwigPyObject, not the
# proxy class (checked in the test below, whose xfail set is computed)
# Origin: plan FT3(h)
@pytest.mark.parametrize("name", _params("iterate"))
def test_iteration(name):
    v, els = make_vector(name, 3)
    items = list(v)
    assert len(items) == 3
    kind = SPEC[name][0]
    if kind in ("value", "shared", "vector"):
        # the same Python class as indexing gives
        assert type(items[0]) is type(v[0])
    assert all(same(name, a, b) for a, b in zip(items, els))
    assert len([x for x in v]) == 3


# Origin: plan FT3(h)
@pytest.mark.parametrize("name", _params("slice"))
def test_slice_and_delete(name):
    v, els = make_vector(name, 3)
    exp = expected(name, els)
    s = v[0:2]
    assert type(s) is type(v)
    assert len(s) == 2
    assert same(name, s[1], exp[1])
    r = v[::-1]
    assert len(r) == 3
    assert same(name, r[0], exp[2])
    assert len(v[1:]) == 2
    del v[0]
    assert len(v) == 2
    assert same(name, v[0], exp[1])
    del v[0:1]
    assert len(v) == 1


# Origin: plan FT3(h)
@pytest.mark.parametrize("name", [pytest.param(n, id=n, marks=[pytest.mark.xfail(strict=True, reason=KNOWN["all"].get(n, BUG_SLICE))])
                                  for n in VECTORS])
def test_slice_starting_beyond_the_end_is_empty(name):
    v, els = make_vector(name, 3)
    assert len(v[3:]) == 0
    assert len(v[5:]) == 0


# bug 75: ArrayAd's copy constructor shares the data and its operator=
# copies into the existing data (array_ad.h:51-55 and :62-86). A vector
# of ArrayAd shifts elements with operator= when one is erased, so the arrays
# that were pushed (which share their data with the elements) change.
# Origin: plan FT3(h)
@pytest.mark.xfail(strict=True, reason="bug 75: erasing from a vector_ArrayAd_* writes through the data shared with the pushed arrays")
@pytest.mark.parametrize("name", ["vector_ArrayAd_double_1", "vector_ArrayAd_double_2", "vector_ArrayAd_double_3", "vector_ArrayAd_double_4"])
def test_erase_leaves_the_pushed_arrays_alone(name):
    v, els = make_vector(name, 3)
    before = [e.value.copy() for e in els]
    del v[0]
    assert all(np.array_equal(e.value, b) for e, b in zip(els, before))


# Origin: plan FT3(h)
@pytest.mark.parametrize("name", _params("pop"))
def test_pop_clear_copy(name):
    v, els = make_vector(name, 3)
    exp = expected(name, els)
    w = type(v)(v)
    assert len(w) == 3
    last = v.pop()
    assert same(name, last, exp[2])
    assert len(v) == 2
    assert len(w) == 3  # the copy is independent
    v.clear()
    assert len(v) == 0
    with pytest.raises(IndexError):
        v.pop()
    assert len(w) == 3


# Origin: plan FT3(h)
@pytest.mark.parametrize(
    "name", [n for n in VECTORS if SPEC[n][0] in ("prim", "value") and n not in ("vector_Time", "vector_spectrum")]
)
def test_push_back_set_item_insert(name):
    kind, maker, _ = SPEC[name]
    v = getattr(rf, name)()
    e0, e1, e2 = maker(0), maker(1), maker(2)
    v.push_back(e0)
    v.append(e1)
    assert len(v) == 2
    v[0] = e2
    assert same(name, v[0], e2)
    assert same(name, v[1], e1)
    v[-1] = e0
    assert same(name, v[1], e0)
    # insert takes an iterator, not an index
    v.insert(v.begin(), e1)
    assert len(v) == 3
    assert same(name, v[0], e1)
    with pytest.raises(IndexError):
        v[3] = e0


# Origin: plan FT3(h)
@pytest.mark.xfail(strict=True, reason=BUG_SPECTRUM)
def test_vector_spectrum_push_back():
    v = rf.vector_spectrum()
    v.push_back(SPEC["vector_spectrum"][1](0))
    assert len(v) == 1


# Origin: plan FT3(h)
@pytest.mark.parametrize("name", [n for n in VECTORS if SPEC[n][0] == "prim"])
def test_resize_assign_front_back_swap(name):
    kind, maker, _ = SPEC[name]
    v = getattr(rf, name)()
    v.assign(3, maker(1))
    assert len(v) == 3
    assert v.front() == maker(1) and v.back() == maker(1)
    v.resize(5)
    assert len(v) == 5
    v.resize(1)
    assert len(v) == 1
    w = getattr(rf, name)([maker(0), maker(2)])
    v.swap(w)
    assert len(v) == 2 and len(w) == 1
    assert list(v) == [maker(0), maker(2)]
    assert v.empty() is False and len(v) == v.size()


# Origin: plan FT3(h)
@pytest.mark.parametrize("name", [n for n in VECTORS if SPEC[n][0] == "prim"])
def test_primitive_conversions(name):
    cls = getattr(rf, name)
    maker = SPEC[name][1]
    # a list or a tuple is a sequence, an integer is a size
    assert list(cls((maker(0), maker(1)))) == [maker(0), maker(1)]
    assert len(cls(3)) == 3
    with pytest.raises(TypeError):
        cls([object()])
    with pytest.raises(TypeError):
        cls(-1)
    with pytest.raises(TypeError):
        cls(object())
    with pytest.raises(TypeError):
        cls(2.5)


# Origin: plan FT3(h)
def test_primitive_ranges_are_not_converted():
    # an element out of range, or of the wrong kind, is an error and is not truncated
    with pytest.raises(TypeError):
        rf.vector_unsigned_char([256])
    with pytest.raises(TypeError):
        rf.vector_short_int([70000])
    with pytest.raises(TypeError):
        rf.vector_int([2 ** 40])
    with pytest.raises(TypeError):
        rf.vector_int([1.5])
    assert list(rf.vector_unsigned_char([0, 255])) == [0, 255]
    # a float vector holds float32
    assert list(rf.vector_float([0.1])) == [float(np.float32(0.1))]
    # a numpy float array is a sequence of doubles, a numpy int array is not one of ints
    assert list(rf.vector_double(np.array([1.0, 2.0]))) == [1.0, 2.0]
    with pytest.raises(TypeError):
        rf.vector_int(np.array([1, 2]))


# Origin: plan FT3(h)
@pytest.mark.parametrize("name", [n for n in VECTORS if SPEC[n][0] in ("shared", "value") and n != "vector_Time"])
def test_wrong_element_type_is_rejected(name):
    # (never None for a shared_ptr: bug 33)
    v = getattr(rf, name)()
    with pytest.raises(TypeError):
        v.push_back("not an element")
    with pytest.raises(TypeError):
        v.push_back(5)
    with pytest.raises(TypeError):
        getattr(rf, name)(["not an element"])


# bug 73: crash. push_back, append, insert and item assignment of an
# instance of a derived class into a vector of shared_ptr<Base>: SWIG's
# SWIG_Python_ConvertPtrAndOwn asserts "badly formed typemap which will lead
# to a memory leak" (own is null: the casting to the base needs new memory).
# The assert is off in a Release build, which leaks. The list constructor and
# an argument of a C++ function take the same instances. Changed 2026-12-08:
# skips in a build with NDEBUG.
# Origin: plan FT3(h)
CHEAP_DERIVED = {
    "vector_absorber_vmr": "rf.AbsorberVmrLevel(p, np.full(p.number_level, 1e-6), 'CO2')",
    "vector_aerosol_extinction": "rf.AerosolExtinctionLevel(p, np.full(p.number_level, 1e-3), 'Kahn_2b')",
    "vector_xsec_table": "rf.XSecTableSimple(rf.ArrayWithUnit_double_1(np.array([1.0, 2.0]), 'cm^-1'), "
                         "rf.ArrayWithUnit_double_2(np.ones((2, 2)), 'cm^2'), 1.0)",
}


@pytest.mark.parametrize("name", sorted(CHEAP_DERIVED))
def test_push_back_of_a_derived_instance_aborts(name):
    skip_unless_c_asserts("SWIG's assert(own) is off, the push_back leaks")
    r = subprocess.run([sys.executable, "-c", textwrap.dedent(f"""
        import numpy as np
        import refractor.framework as rf
        p = rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0], 10)
        e = {CHEAP_DERIVED[name]}
        v = rf.{name}()
        v.push_back(e)
        """)], capture_output=True, text=True)
    assert_crashed(r, "Assertion `own' failed")


# bug 72: crash. vector_SpectralDomain and vector_SpectralRange hold
# boost::shared_ptr (spectral_domain.i, spectral_range.i), so a vector of a
# given size, or resize(), holds null pointers. Indexing returns a proxy of the
# null pointer instead of None and a member access dereferences it: segfault.
# Changed 2026-12-08: any crash (a sanitizer build reports it, status 1).
# Origin: plan FT3(h)
@pytest.mark.parametrize("name,attr", [("vector_SpectralDomain", "data"), ("vector_SpectralRange", "data")])
def test_default_element_of_spectral_vectors_crashes(name, attr):
    r = subprocess.run([sys.executable, "-c", textwrap.dedent(f"""
        from refractor import framework as rf
        v = rf.{name}(2)
        v[0].{attr}
        """)], capture_output=True, text=True)
    assert_crashed(r)


# Passing to C++ and returning. Where each type goes in and out:
#   vector_int, vector_string, vector_ArrayAd_double_3, vector_double_with_unit,
#   vector_absorber_vmr, vector_altitude, vector_xsec_table, vector_GenericObject
# The others are taken or returned by no wrapped class function (a scan of the
# docstrings of every class method), the entries of NO_CPP_USER.
NO_CPP_USER = {
    "vector_float", "vector_short_int", "vector_unsigned_char", "vector_Time", "vector_SpectralDomain", "vector_SpectralRange",
    "vector_ArrayAd_double_1", "vector_ArrayAd_double_2", "vector_ArrayAd_double_4", "vector_auto_derivative",
    "vector_named_spectrum", "vector_optical_properties_lsi", "vector_optical_properties_pca",
    "vector_optical_properties_wrt_input", "vector_optical_properties_wrt_rt", "vector_sample_grid", "vector_solar_model",
    "vector_spectrum", "vector_spectrum_effect", "vector_vector_spectrum_effect", "vector_absco", "vector_gas_absorption",
    "vector_aerosol_extinction", "vector_aerosol_property", "vector_level1b", "vector_double",
}


# Origin: plan FT3(h)
def test_every_vector_has_a_cpp_path_or_is_listed():
    with_path = {"vector_int", "vector_string", "vector_ArrayAd_double_3", "vector_double_with_unit", "vector_absorber_vmr",
                 "vector_altitude", "vector_xsec_table", "vector_GenericObject"}
    assert with_path | NO_CPP_USER == set(VECTORS)
    assert not (with_path & NO_CPP_USER)


# Origin: plan FT3(h)
def test_cpp_vector_int_in_and_out():
    u = rf.DirectorExampleUser()
    u.set_vec_int(rf.vector_int([3, 4, 5]))
    r = u.value_vec_int()
    # a std::vector<int> result is a tuple, not a vector_int
    assert r == (3, 4, 5)
    u.set_vec_int([6, 7])
    assert u.value_vec_int() == (6, 7)
    u.set_vec_int((8, 9))
    assert u.value_vec_int() == (8, 9)
    u.set_vec_int([])
    assert u.value_vec_int() == ()
    with pytest.raises(TypeError):
        u.set_vec_int(["a"])
    with pytest.raises(TypeError):
        u.set_vec_int(3)


# Origin: plan FT3(h)
def test_cpp_vector_string_in_and_out():
    sg = sst.sample_grid_domain()
    sg.sv_name = rf.vector_string(["x", "yy"])
    assert sg.sv_name == ("x", "yy")
    sg.sv_name = ["z"]
    assert sg.sv_name == ("z",)
    with pytest.raises(TypeError):
        sg.sv_name = [1, 2]


# Origin: plan FT3(h)
def test_cpp_vector_array_ad_3_in_and_out():
    v = rf.vector_ArrayAd_double_3()
    v.push_back(rf.ArrayAd_double_3(np.arange(8.0).reshape(2, 2, 2)))
    p = rf.AerosolPhaseFunctionPassThruHelper(v)
    r = p.phase_function_moments_per_particle()
    assert len(r) == 1
    assert type(r) in (list, tuple)  # (the elements are raw SwigPyObject, bug 71)
    # a list of ArrayAd is not taken, bug 70 (test_from_list)
    with pytest.raises(TypeError):
        rf.AerosolPhaseFunctionPassThruHelper([rf.ArrayAd_double_3(np.ones((2, 2, 2)))])


# Origin: plan FT3(h)
def test_cpp_vector_double_with_unit_in():
    lb = rf.vector_double_with_unit()
    lb.push_back(rf.DoubleWithUnit(1.0, "cm^-1"))
    ub = rf.vector_double_with_unit()
    ub.push_back(rf.DoubleWithUnit(2.0, "cm^-1"))
    sb = rf.SpectralBound(lb, ub)
    assert sb.number_spectrometer == 1
    assert sb.lower_bound(0).value == 1.0
    # a list of DoubleWithUnit is not taken, bug 70
    with pytest.raises(TypeError):
        rf.SpectralBound([rf.DoubleWithUnit(1.0, "cm^-1")], [rf.DoubleWithUnit(2.0, "cm^-1")])


# Origin: plan FT3(h)
def test_cpp_vectors_of_shared_ptr_in_as_list_and_as_vector_object():
    c = sst.shared_ctx()
    pr, tm, alt = c.any(rf.Pressure), c.any(rf.Temperature), c.any(rf.Altitude)
    vmr, xs = c.build("AbsorberVmrLevel"), c.build("XSecTableSimple")
    a = rf.AbsorberXSec([vmr], pr, tm, [alt], [xs])
    assert a.number_spectrometer() == 1
    # the vector objects themselves, made from a list: the same call
    a2 = rf.AbsorberXSec(rf.vector_absorber_vmr([vmr]), pr, tm, rf.vector_altitude([alt]), rf.vector_xsec_table([xs]))
    assert a2.number_spectrometer() == 1
    # a tuple is a sequence too
    a3 = rf.AbsorberXSec((vmr,), pr, tm, (alt,), (xs,))
    assert a3.number_spectrometer() == 1
    # the wrong element class in the list
    with pytest.raises(TypeError):
        rf.AbsorberXSec([alt], pr, tm, [alt], [xs])
    with pytest.raises(TypeError):
        rf.AbsorberXSec(vmr, pr, tm, [alt], [xs])


# Origin: plan FT3(h)
def test_cpp_vector_generic_object_returned():
    fm = sst.shared_ctx().any(rf.ForwardModel)
    sl = fm.subobject_list
    # a std::vector of shared_ptr to a wrapped class comes back as a tuple of the
    # most-derived wrapped objects when asked to convert; here GenericObject
    assert isinstance(sl, tuple) and len(sl) > 3
    assert all(isinstance(x, rf.GenericObject) for x in sl)
    v = rf.vector_GenericObject(sl)
    assert len(v) == len(sl)


# Origin: plan FT3(h)
def test_cpp_director_example_vector_list_roundtrip(serial):
    u = rf.DirectorExampleUser()
    els = [rf.DirectorExample(1, "a"), rf.DirectorExample(2, "b")]
    u.set_vec(els)
    r = u.value_vec()
    assert isinstance(r, list) and len(r) == 2
    assert [x.__class__.__name__ for x in r] == ["DirectorExample"] * 2
