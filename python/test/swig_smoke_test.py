# Smoke test of every wrapped class (plan FT3(d)): construct it, str(), a
# pickle round trip and a read of every %python_attribute.
#
# The list of classes is generated from the .i files (test_support/
# swig_class_table.py), so it can't go stale. How to get an instance of a
# class is in test_support/swig_smoke_table.py (FACTORY: a constructor call;
# else an instance of that exact type from the serialized configuration
# fixtures; else a constructor with no arguments), and a class that can't be
# built is in EXCEPTION there, with the reason. An abstract class (the
# wrapper has no constructor for it) is checked to be so, and its attributes
# are read through its subclasses.
#
# It is only about what a Python user sees, so it can be the target of the
# F5 change of wrapper.
import pickle
import re
import subprocess
import sys
import textwrap

import pytest
from refractor import framework as rf
from test_support import *
from test_support import swig_class_table as sct
from test_support import swig_smoke_table as sst
from test_support.crash_support import assert_crashed, skip_unless_blitz_checks

CLASSES = sct.swig_classes()
# a class template is wrapped through its %template instances (ArrayAd_*, ...)
TEMPLATES = sorted(n for n, e in CLASSES.items() if e["template"])
# classes defined in the .i files that this build doesn't have, with the reason
NOT_IN_MODULE = {
    # bug 58: the generated module has __all__ = ["PressureImpBase"]
    "PressureImpBaseCache": "bug 58: not exported by refractor.framework (the class is in refractor.framework_swig.pressure_imp_base)",
}
# classes of an optional part of the build: not in the module when the part
# isn't built; when it is, in the module but not smoke tested (no
# serialization; their own tests cover them)
OSS_CLASSES = ["OssForwardModel", "OssModifiedOutputs", "OssFixedOutputs", "OssFixedInputs",
               "OssModifiedInputs", "OssMasters", "OssRetrievalFlags"]
LUA_CLASSES = ["L2FpConfigurationLua", "LuaCallback", "LuaState", "LuabindIterator", "LuabindObject"]
NOT_SMOKE_TESTED = {}
# Origin: F0 step 9a, a new bug row: the Lua classes were always listed as
# not built, so in a Lua build test_every_class_accounted_for failed
for _names, _flag, _absent, _present in [
        (OSS_CLASSES, "OssMasters", "OSS is not built here",
         "an OSS class: tested in the OSS variant (F0 step 2a), not by the smoke test"),
        (LUA_CLASSES, "LuaState", "Lua is not built in this build",
         "a Lua class: tested by lua_test.py and lib/Lua's C++ tests, not by the smoke test")]:
    for _n in _names:
        if hasattr(rf, _flag):
            NOT_SMOKE_TESTED[_n] = _present
        else:
            NOT_IN_MODULE[_n] = _absent
# Pickling a class that has %pickle_serialization but whose str() holds an
# address, or that compares in another way: compared by type only
PICKLE_BY_TYPE = {}
# (class, attribute) -> reason, attributes that raise for the instance the
# smoke test has (they need an attached state vector, a run, ...)
RAISES = sst.BAD_ATTRIBUTE

_instances = {}


def get_ctx():
    return sst.shared_ctx()


@pytest.fixture(scope="module", autouse=True)
def _release_instances():
    """The instances hold the fixtures' objects (gigabytes): drop them when
    this module's tests are done, not at the end of the session"""
    yield
    _instances.clear()
    sst.release_shared_ctx()


def instance(name):
    if name not in _instances:
        try:
            _instances[name] = get_ctx().build(name)
        except sst.NotConstructible as e:
            _instances[name] = e
    if isinstance(_instances[name], sst.NotConstructible):
        raise _instances[name]
    return _instances[name]


MODULE_CLASSES = sorted(n for n, e in CLASSES.items()
                        if not e["template"] and n not in NOT_IN_MODULE and n not in NOT_SMOKE_TESTED)
BUILT_NAMES = [n for n in MODULE_CLASSES if n not in sst.EXCEPTION]


def _static_abstract(name):
    """Abstract without building anything from the fixtures: no factory, not one of the
    classes the fixtures hold (sst.FIXTURE_ONLY), and the wrapper refuses to construct it with no arguments and lists no
    constructor with arguments in its docstring (test_abstract_classes
    checks the answer against the real build)."""
    if name in sst.FACTORY or name in sst.FIXTURE_ONLY:
        return False
    cls = getattr(rf, name)
    try:
        cls()
    except (RuntimeError, AttributeError) as e:
        if not str(e).startswith(sst.ABSTRACT_MESSAGES):
            return False
        doc = (cls.__init__.__doc__ or "").replace("\n", " ")
        return not re.search(r"::%s\(\s*[^)\s]" % name, doc)
    except Exception:
        return False
    return False


ABSTRACT_NAMES = [n for n in BUILT_NAMES if _static_abstract(n)]
CONCRETE_NAMES = [n for n in BUILT_NAMES if n not in ABSTRACT_NAMES]


def _is_abstract(name):
    try:
        instance(name)
    except sst.NotConstructible:
        return True
    return False


def _attribute_names(name):
    """The %python_attribute names of the class and its bases"""
    names = []
    for k in getattr(rf, name).__mro__:
        e = CLASSES.get(k.__name__, {})
        for a in e.get("attributes", ()):
            # a protected one aborts the process, bug 57 below
            if (a not in [x for _, x in names] and a not in sst.SKIP_ATTRIBUTE_NAMES and a not in e["protected"]
                    and (k.__name__, a) not in sst.UPDATE_FIRST_ATTRIBUTE):
                names.append((k.__name__, a))
    return names


# Origin: plan FT3(d)
def test_every_class_accounted_for():
    # a class of the .i files is in the module, or in NOT_IN_MODULE
    missing = sorted(n for n in CLASSES if not CLASSES[n]["template"] and n not in NOT_IN_MODULE and not hasattr(rf, n))
    assert not missing, f"classes in the .i files but not in the module, add them to NOT_IN_MODULE: {missing}"
    stale = sorted(n for n in NOT_IN_MODULE if n not in CLASSES or (hasattr(rf, n) and not NOT_IN_MODULE[n].startswith("bug")))
    assert not stale, f"NOT_IN_MODULE entries that are in the module or not in the .i files: {stale}"
    absent = sorted(n for n in NOT_SMOKE_TESTED if n not in CLASSES or not hasattr(rf, n))
    assert not absent, f"NOT_SMOKE_TESTED entries that are not in the module or not in the .i files: {absent}"
    # every EXCEPTION is a class of the .i files and has a reason
    bad = sorted(n for n in sst.EXCEPTION if n not in CLASSES)
    assert not bad, f"EXCEPTION entries that are not classes of the .i files: {bad}"
    assert all(sst.EXCEPTION.values())
    # every other class can be built, or is abstract
    unbuilt = []
    for n in BUILT_NAMES:
        try:
            instance(n)
        except sst.NotConstructible:
            pass
        except Exception as e:
            unbuilt.append((n, repr(e)[:100]))
    assert not unbuilt, f"classes with no factory, add one to FACTORY or the class to EXCEPTION: {unbuilt}"


# Origin: plan FT3(d)
def test_no_stale_exceptions():
    # an EXCEPTION that a no-argument constructor now handles should be removed
    for n, reason in sst.EXCEPTION.items():
        if reason.startswith(("deleted", "moved")):
            continue
        with pytest.raises(Exception):
            getattr(rf, n)()


# Origin: plan FT3(d)
def test_counts():
    # recorded so a change of the wrapper that drops classes is noticed
    built = [n for n in BUILT_NAMES if not _is_abstract(n)]
    abstract = [n for n in BUILT_NAMES if _is_abstract(n)]
    print(f"classes in the .i files {len(CLASSES)}: templates {len(TEMPLATES)}, "
          f"not in the module {len(NOT_IN_MODULE)}, exceptions {len(sst.EXCEPTION)}, "
          f"abstract {len(abstract)}, smoke tested {len(built)}")
    assert len(built) > 250


# Origin: plan FT3(d)
@pytest.mark.parametrize("name", ABSTRACT_NAMES)
def test_abstract_classes(name):
    # the wrapper has no usable constructor, and the build agrees
    with pytest.raises((RuntimeError, AttributeError)):
        getattr(rf, name)()
    with pytest.raises(sst.NotConstructible):
        instance(name)


# Origin: plan FT3(d)
@pytest.mark.parametrize("name", CONCRETE_NAMES)
def test_construct(name):
    o = instance(name)
    assert isinstance(o, getattr(rf, name))
    assert type(o).__name__ == name


# Origin: plan FT3(d)
@pytest.mark.parametrize("name", CONCRETE_NAMES)
def test_str(name):
    s = str(instance(name))
    assert isinstance(s, str) and len(s) > 0


# Classes that declare %pickle_serialization but don't pickle
PICKLE_BUGS = {
}
# What is compared after the round trip, when str() isn't the whole value
PICKLE_COMPARE = {
    # the observers are not in the archive (to FT3(f)), the values are
    "StateVector": lambda a, b: list(a.state) == list(b.state),
    # Origin: F0 step 9, bug 61
    "FdForwardModel": lambda a, b: (a.num_channels == b.num_channels and
                                    list(a.state_vector.state) == list(b.state_vector.state) and
                                    list(a.spectral_domain(0).data) == list(b.spectral_domain(0).data)),
    # Origin: F0 step 9, bug 64
    "FmNLLSProblem": lambda a, b: (a.parameter_size == b.parameter_size and
                                   a.residual_size == b.residual_size),
}


def _pickle_params():
    res = []
    for n in CONCRETE_NAMES:
        if CLASSES[n]["pickle"]:
            marks = []
            if n in PICKLE_BUGS:
                marks.append(pytest.mark.xfail(strict=True, reason=PICKLE_BUGS[n]))
            res.append(pytest.param(n, marks=marks, id=n))
    return res


# Origin: plan FT3(d)
@require_serialize
@pytest.mark.parametrize("name", _pickle_params())
def test_pickle(name):
    o = instance(name)
    o2 = pickle.loads(pickle.dumps(o))
    assert type(o2) is type(o)
    if name in PICKLE_COMPARE:
        assert PICKLE_COMPARE[name](o, o2)
    elif " at 0x" in str(o):
        # str() is the default representation with an address: the type only
        assert " at 0x" in str(o2)
    else:
        assert str(o2) == str(o)


# Origin: plan FT3(d)
@pytest.mark.parametrize("name", CONCRETE_NAMES)
def test_attributes(name):
    o = instance(name)
    for declaring, a in _attribute_names(name):
        if (declaring, a) in RAISES:
            continue
        try:
            getattr(o, a)
        except Exception as e:
            raise AssertionError(f"{name}.{a} raised {e!r}"[:300]) from e


# Every attribute of the .i files is read, for the class that declares it or
# for a subclass (an abstract class has none of its own). The attributes of
# these classes are not: the class and every subclass is abstract or in
# EXCEPTION (the Spurr_*_Base classes have a LIDORT or VLIDORT subclass that
# the wrapper makes only as an output of a call).
UNREAD_CLASSES = {
    "AsciiTableFile", "BadSampleNoiseModel", "CompositePerturbation", "HdfConstant", "L2FpConfiguration",
    "ObservationSvImpBase", "Perturbation", "PerturbationBuilder", "RadiativeTransferImpBase",
    "Spurr_Brdf_Sup_Accessories_Base", "Spurr_Brdf_Sup_Masters_Base", "Spurr_Inputs_Base", "Spurr_L_Inputs_Base",
    "Spurr_Lcs_Masters_Base", "Spurr_Masters_Base", "StokesCoefficientImpBase", "VLidort_Vbrdf_Sup_Accessories",
}


# Origin: plan FT3(d)
def test_every_attribute_is_read():
    unread = set()
    total = read = 0
    for name, e in CLASSES.items():
        if e["template"] or name in NOT_IN_MODULE or name in NOT_SMOKE_TESTED:
            continue
        for a in e["attributes"]:
            total += 1
            if a in sst.SKIP_ATTRIBUTE_NAMES or a in e["protected"] or (name, a) in sst.UPDATE_FIRST_ATTRIBUTE:
                continue
            if (name, a) in RAISES:
                continue
            cls = getattr(rf, name)
            readers = [n for n in BUILT_NAMES if not _is_abstract(n) and issubclass(getattr(rf, n), cls)]
            if readers:
                read += 1
            else:
                unread.add(name)
    print(f"{total} attributes in the .i files, {read} read, classes without a readable instance: {len(unread)}")
    assert unread == UNREAD_CLASSES


def _run(code):
    return subprocess.run([sys.executable, "-c", textwrap.dedent(code)], capture_output=True, text=True)


# bug 56: crash. GroundImpBase::state_used() (and the same function of
# ObservationSvImpBase) indexes Range(-1, ...) when the object isn't attached
# to a state vector: Blitz aborts in a Debug build, a write before the array
# in Release. state_used() is deleted in F1 step 2b (DR5), the attribute is
# not read by the tests above. Changed 2026-12-08: skips in a build without
# Blitz's range checks (the write before the array is undefined behaviour).
# Origin: plan FT3(d)
def test_state_used_unattached_crashes():
    skip_unless_blitz_checks("Range(-1, ...)")
    r = _run(f"""
        import refractor.framework as rf
        m = rf.read_shelve({serialized_test_data_dir + "coxmunk_lambertian_example_config.bin.gz"!r})
        m["ground"].lambertian.state_used
        """)
    assert_crashed(r, "Bad array slice")


# bug 57: crash. aerosol_extinction_imp_base.i:57 declares the
# protected AerosolExtinctionImpBase::total_aod() (aerosol_extinction_imp_base.h:80)
# as a %python_attribute. On an object that isn't a Python subclass the
# director's "'self' is not a director" exception is thrown where nothing can
# catch it and the process aborts (std::terminate). The attribute is not read
# by test_attributes.
# Origin: plan FT3(d)
def test_protected_attribute_total_aod_aborts():
    r = _run("""
        import numpy as np
        import refractor.framework as rf
        p = rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0], 10)
        a = rf.AerosolExtinctionLevel(p, np.full(p.number_level, 1e-3), "Kahn_2b")
        a.total_aod
        """)
    assert_crashed(r, "'self' is not a director")


# Origin: plan FT3(d); F0 step 9, bug 59. The attributes of MaxAPosteriori
# that use the current parameters X (X - Xa, and the ones built on it)
# aborted in a Debug build (a null read or a RuntimeError on the size in
# Release) before the parameters had been set once: X was empty. Now each
# raises. A subprocess, so a regression shows as a crash.
@pytest.mark.parametrize("attr", sorted(a for c, a in sst.UPDATE_FIRST_ATTRIBUTE))
def test_max_a_posteriori_attribute_before_update_raises(attr):
    r = _run("""
        import numpy as np
        import refractor.framework as rf
        m = rf.read_shelve(%r)
        sv = m["state_vector"]
        n = sv.observer_claimed_size
        mp = rf.MaxAPosterioriStandard([m["forward_model"]], [m["observation"]], sv, np.zeros(n), np.eye(n))
        try:
            mp.%s
        except RuntimeError as e:
            print("raised:", e)
        """ % (serialized_test_data_dir + "lambertian_example_config.bin.gz", attr))
    assert r.returncode == 0, r.stderr
    assert "raised:" in r.stdout and "parameters" in r.stdout


# bug 65: %python_attribute_derived (absorber_absco.i:48-49) declares
# the C++ function but makes no property, and Absorber doesn't derive from the
# RtAtmosphere that defines the property, so AbsorberAbsco has only
# _v_number_spectrometer() and _v_number_layer().
# Origin: plan FT3(d)
@pytest.mark.xfail(strict=True, reason="bug 65: %python_attribute_derived makes no property for AbsorberAbsco.number_layer")
def test_absorber_absco_derived_attributes():
    a = instance("AbsorberAbsco")
    assert a.number_layer == a._v_number_layer()
    assert a.number_spectrometer == a._v_number_spectrometer()


# bug 58: pressure_imp_base.i leaves PressureImpBaseCache out of the
# generated module's __all__, so it is not in refractor.framework
# (TemperatureImpBaseCache is).
# Origin: plan FT3(d)
@pytest.mark.xfail(strict=True, reason="bug 58: PressureImpBaseCache is not exported by refractor.framework")
def test_pressure_imp_base_cache_exported():
    assert hasattr(rf, "PressureImpBaseCache")
