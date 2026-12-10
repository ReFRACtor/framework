# Tests of the observer machinery (plan FT3(f)): registration in a
# constructor, in load() after a serialization round trip and from Python;
# notification; removal on destruction; the serialized observer lists; and the
# two chains the maintainer kept on purpose at the FT2 sitting (DR9, DR24):
# the NamedSpectrum notifications and SampleGrid -> Ils -> Instrument.
#
# An observer is held by its observable by a weak pointer, so an observer that
# Python drops is gone; add_observer_and_keep_reference makes C++ hold it.
# Only a few of the Observer<T> templates are directors, so only for those a
# Python subclass is called (swig_director_test.py has each of them with an
# exception and a pickle); the others are watched by a
# CacheInvalidatedObserver, which every Observable takes.
import gc
import pickle
import subprocess
import sys
import textwrap
import weakref

import numpy as np
import pytest
from refractor import framework as rf
from refractor.framework_swig import named_spectrum as _ns
from test_support import *
from test_support import swig_smoke_table as sst
from test_support.crash_support import assert_crashed

CONFIG = serialized_test_data_dir + "lambertian_example_config.bin.gz"
SD = rf.SpectralDomain(np.linspace(12900.0, 13000.0, 11), rf.Unit("cm^-1"))
WINDOW = rf.SpectralWindowRange(rf.ArrayWithUnit_double_3(np.array([[[12850.0, 13050.0]]]), "cm^-1"))
UNIT = rf.Unit("W / cm^2 / sr / cm^-1")


class Log:
    """Where the observers write what they were told"""

    def __init__(self):
        self.events = []

    def __call__(self, *e):
        self.events.append(e)

    def kinds(self):
        return [e[0] for e in self.events]


class WatchSv(rf.ObserverStateVector):
    def __init__(self, log):
        super().__init__()
        self.log = log

    def notify_add(self, sv):
        self.log("add", sv.observer_claimed_size)

    def notify_update(self, sv):
        self.log("update", sv.state.copy())

    def notify_remove(self, sv):
        self.log("remove", sv.observer_claimed_size)


class Invalidated(rf.CacheInvalidatedObserver):
    def __init__(self, log, name="cache"):
        super().__init__()
        self.log = log
        self.name = name

    def invalidate_cache(self):
        self.log("invalidate", self.name)


class Substate(rf.GenericStateImpBase):
    """An observer of the state vector that claims two elements"""

    def __init__(self, log=None, x=(1.0, 2.0)):
        super().__init__()
        self.log = log
        self.init(np.array(x), rf.StateMappingLinear())

    def clone(self):
        return Substate(self.log, self.coefficient.value)

    def update_sub_state_hook(self):
        if self.log:
            self.log("hook", self.coefficient.value.copy())

    def state_vector_name_i(self, i):
        return f"substate {i}"


def disp_grid():
    return sst.disp()


# --------------------------------------------------------------------------
# Registration from Python, notification, removal
# --------------------------------------------------------------------------

# Origin: plan FT3(f). add_observer calls notify_add at once, each update
# calls notify_update with the state vector (its new state), remove_observer
# calls notify_remove.
def test_python_registration_notification_removal():
    log = Log()
    sv = rf.StateVector()
    s = Substate()
    sv.add_observer(s)
    w = WatchSv(log)
    sv.add_observer(w)
    assert log.events == [("add", 2)]
    sv.update_state(np.array([5.0, 6.0]))
    assert log.kinds() == ["add", "update"]
    assert list(log.events[1][1]) == [5.0, 6.0]
    assert list(s.coefficient.value) == [5.0, 6.0]
    sv.remove_observer(w)
    assert log.kinds() == ["add", "update", "remove"]
    sv.update_state(np.array([7.0, 8.0]))
    assert log.kinds() == ["add", "update", "remove"]


# Origin: plan FT3(f). Adding an observer twice registers it once.
def test_add_observer_twice_registers_once():
    log = Log()
    sv = rf.StateVector()
    w = WatchSv(log)
    sv.add_observer(w)
    sv.add_observer(w)
    sv.update_state(np.array([]))
    assert log.kinds().count("update") == 1


# Origin: plan FT3(f). clear_observers removes them all, remove_observer of
# one that was never added does nothing.
def test_clear_observers_and_remove_unknown():
    log = Log()
    sv = rf.StateVector()
    w1, w2 = WatchSv(log), WatchSv(log)
    sv.add_observer(w1)
    sv.remove_observer(w2)
    sv.add_observer(w2)
    sv.clear_observers()
    log.events.clear()
    sv.update_state(np.array([]))
    assert log.events == []


# Origin: plan FT3(f). A cache observer is told on each update and not after
# remove_cache_invalidated_observer.
def test_cache_invalidated_observer_registration():
    log = Log()
    sv = rf.StateVector()
    c = Invalidated(log)
    sv.add_cache_invalidated_observer(c)
    sv.add_cache_invalidated_observer(c)
    sv.update_state(np.array([]))
    assert log.events == [("invalidate", "cache")]
    sv.remove_cache_invalidated_observer(c)
    sv.update_state(np.array([]))
    assert len(log.events) == 1


# Origin: plan FT3(f). The keep-reference form holds the observer after
# Python drops it, the plain form does not.
def test_keep_reference_vs_weak_registration():
    log = Log()
    sv = rf.StateVector()
    kept, plain = WatchSv(log), WatchSv(log)
    wk, wp = weakref.ref(kept), weakref.ref(plain)
    sv.add_observer_and_keep_reference(kept)
    sv.add_observer(plain)
    del kept, plain
    gc.collect()
    assert wk() is not None
    assert wp() is None
    log.events.clear()
    sv.update_state(np.array([]))
    assert log.kinds() == ["update"]


# Origin: plan FT3(f). An observer that Python has destroyed is skipped: the
# next notification does not crash and does not reach it.
@pytest.mark.parametrize("kind", ["state vector observer", "cache observer", "sub state"])
def test_destroyed_observer_is_skipped(kind):
    log = Log()
    sv = rf.StateVector()
    if kind == "state vector observer":
        o = WatchSv(log)
        sv.add_observer(o)
        x = np.array([])
    elif kind == "cache observer":
        o = Invalidated(log)
        sv.add_cache_invalidated_observer(o)
        x = np.array([])
    else:
        o = Substate(log)
        sv.add_observer(o)
        x = np.array([1.0, 2.0])
    wr = weakref.ref(o)
    log.events.clear()
    del o
    gc.collect()
    assert wr() is None
    # the claimed size of a destroyed sub state vector observer is still there
    sv.update_state(x)
    sv.update_state(x)
    assert log.events == []


# Origin: plan FT3(f). The observable goes first: the observer lives on and
# a second observable of it works.
def test_destroyed_observable_leaves_observer():
    log = Log()
    w = WatchSv(log)
    sv = rf.StateVector()
    sv.add_observer(w)
    del sv
    gc.collect()
    sv2 = rf.StateVector()
    sv2.add_observer(w)
    sv2.update_state(np.array([]))
    assert log.kinds() == ["add", "add", "update"]


# Origin: plan FT3(f), bug 111: crash. Observable::notify_update_do
# (observer.h:267) walks the std::list of observers with a range for while an
# observer's notify_update removes itself from it (remove_observer_do erases the
# element the loop is on): SIGSEGV. A subprocess. Changed 2026-12-08: any crash
# is accepted, not only -11 (a sanitizer build reports the use after free).
def test_observer_removes_itself_during_notification_crashes():
    code = textwrap.dedent("""
        import numpy as np
        from refractor import framework as rf
        class SelfRemoving(rf.ObserverStateVector):
            def notify_update(self, sv):
                sv.remove_observer(self)
        sv = rf.StateVector()
        a, b = SelfRemoving(), SelfRemoving()
        sv.add_observer(a)
        sv.add_observer(b)
        sv.update_state(np.array([]))
        sv.update_state(np.array([]))
        print("survived")
    """)
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert_crashed(r)
    assert "survived" not in r.stdout


# --------------------------------------------------------------------------
# Registration in a constructor and in load()
# --------------------------------------------------------------------------

class PySampleGrid(rf.SampleGridImpBase):
    def __init__(self):
        super().__init__(np.array([0.0]))

    def _v_sample_grid(self):
        return SD

    def _v_sub_state_identifier(self):
        return "pysamplegrid"

    def state_vector_name_i(self, i):
        return "pysamplegrid 0"

    def clone(self):
        return PySampleGrid()


class PyIls(rf.IlsImpBase):
    """Registers with its sample grid in the C++ constructor"""

    def __init__(self, grid, log):
        super().__init__(grid, rf.DoubleWithUnit(0.0, "cm^-1"))
        self.log = log

    def apply_ils(self, wn, rad, pixels):
        pixels = np.array(pixels)
        if isinstance(rad, rf.ArrayAd_double_1):
            return rf.ArrayAd_double_1(rad.value[pixels])
        return rad[pixels]

    def notify_update(self, grid):
        self.log("ils notified")
        super().notify_update(grid)

    def pixel_grid(self):
        return SD

    def clone(self):
        return PyIls(self.sample_grid(), self.log)


# Origin: plan FT3(f), constructor registration, DR9/DR24 chain. The IlsImpBase
# constructor registers the Ils with its sample grid (a Python override of
# notify_update is called, Ils is a director through IlsImpBase) and the
# IlsInstrument constructor registers with the Ils.
def test_registration_in_constructors():
    log = Log()
    grid = PySampleGrid()
    ils = PyIls(grid, log)
    sv = rf.StateVector()
    sv.add_observer(grid)
    inst = rf.IlsInstrument([ils])
    c = Invalidated(log, "instrument")
    inst.add_cache_invalidated_observer(c)
    sv.update_state(np.array([3.0]))
    assert ("ils notified",) in log.events
    assert ("invalidate", "instrument") in log.events
    assert log.kinds().index("ils notified") < log.kinds().index("invalidate")


def _dispersion_chain():
    sg = sst.disp()
    ils = rf.IlsGrating(sg, sst.ils_linear_table())
    inst = rf.IlsInstrument([ils])
    return inst


# Origin: plan FT3(f), registration in load(). After a pickle round trip the
# Ils observes its sample grid again and the Instrument observes the Ils: a
# change of the dispersion in the copy reaches an observer of the copy.
def test_registration_in_load_after_pickle():
    log = Log()
    inst = pickle.loads(pickle.dumps(_dispersion_chain()))
    grid = inst.ils(0).sample_grid()
    c_sg, c_ils, c_inst = Invalidated(log, "grid"), Invalidated(log, "ils"), Invalidated(log, "instrument")
    grid.add_cache_invalidated_observer(c_sg)
    inst.ils(0).add_cache_invalidated_observer(c_ils)
    inst.add_cache_invalidated_observer(c_inst)
    grid.update_sub_state(rf.ArrayAd_double_1(np.array([12870.0, 0.2])), np.zeros((0, 0)))
    assert {e[1] for e in log.events} == {"grid", "ils", "instrument"}


# Origin: plan FT3(f), the serialized observer lists. Written with the
# observable and the observer in one object graph (a GenericObjectMap), the
# link is restored; the observable written alone has no observers after the
# read (observer.h: only observers that are serialized in the same archive are kept).
def test_serialized_observer_lists(tmp_path):
    sv = rf.StateVector()
    grid = sst.disp()
    sv.add_observer(grid)
    m = rf.GenericObjectMap()
    m["sv"] = sv
    m["grid"] = grid
    path = str(tmp_path / "both.bin.gz")
    rf.write_shelve(path, m)
    back = rf.read_shelve(path)
    before = back["grid"].coefficient.value.copy()
    back["sv"].update_state(np.array([12880.0, 0.3]))
    assert list(back["grid"].coefficient.value) == [12880.0, 0.3]
    assert list(before) != [12880.0, 0.3]
    # the observable alone
    alone = str(tmp_path / "alone.bin.gz")
    rf.write_shelve(alone, sv)
    sv2 = rf.read_shelve(alone)
    # the claimed size is data of the state vector and comes back, the
    # observer behind it does not: an update reaches nobody
    assert sv2.observer_claimed_size == 2
    sv2.update_state(np.array([1.0, 2.0]))
    assert list(grid.coefficient.value) == list(sst.disp().coefficient.value)


class HoldsCxx(rf.GenericStateImpBase):
    """A Python subclass holding a C++ object: writing it into an archive
    pickles it, and pickling the C++ object writes a second archive in the
    middle of the first"""

    def __init__(self, extra=None):
        super().__init__()
        self.extra = extra
        self.init(np.array([1.0, 2.0]), rf.StateMappingLinear())

    def clone(self):
        return HoldsCxx(self.extra)

    def state_vector_name_i(self, i):
        return f"holds {i}"


# Origin: F0 step 9, bug 185: the observable and its observer are written
# after an object whose pickle writes an archive of its own ("a" is written
# first, the map is sorted). That nested write cleared the marks of the
# enclosing write, so the state vector's observer list came back empty.
@pytest.mark.parametrize("how", ["bin", "xml", "string"])
def test_serialized_observer_lists_after_a_nested_write(tmp_path, how):
    sv = rf.StateVector()
    grid = sst.disp()
    sv.add_observer(grid)
    m = rf.GenericObjectMap()
    m["a"] = HoldsCxx(rf.PressureSigma([0, 0, 0], [0.3, 0.6, 1.0], 10))
    m["b"] = sv
    m["c"] = grid
    if how == "string":
        back = rf.serialize_read_binary(rf.serialize_write_binary(m))
    else:
        path = str(tmp_path / f"m.{how}")
        rf.write_shelve(path, m)
        back = rf.read_shelve(path)
    assert back["a"].extra.surface_pressure.value.value == 10.0
    back["b"].update_state(np.array([12880.0, 0.3]))
    assert list(back["c"].coefficient.value) == [12880.0, 0.3]


# --------------------------------------------------------------------------
# The NamedSpectrum notifications (DR9)
# --------------------------------------------------------------------------

class SpectrumVectorObserver(_ns.ObserverNamedSpectrumVector):
    def __init__(self):
        super().__init__()
        self.got = []

    def notify_update(self, v):
        self.got.append(list(v))


class SpectrumPtrObserver(rf.ObserverPtrNamedSpectrum):
    def __init__(self):
        super().__init__()
        self.got = []

    def notify_update(self, s):
        self.got.append(s)


# The wavenumbers of the two DR9 tests below: on the grid of the reduced ABSCO
# tables of test/unit/data/in/absco (one point every 10 cm^-1 here) as well as
# the full ones. Changed 2026-12-08: both tests used 12950 to 13050 in steps of
# 25, which only the full tables have.
STOKES_SD = rf.SpectralDomain(np.arange(12950.0, 13000.0, 10.0), rf.Unit("cm^-1"))


# Origin: plan FT3(f), DR9 (the vector notification kept on purpose). An
# observer attached to the RT (RadiativeTransferFixedStokesCoefficient), a
# run of reflectance(): it receives one NamedSpectrum for each Stokes
# component with the spectral domain and the spectral index, and each equals a
# column of stokes() with the Jacobian of stokes_and_jacobian().
def test_stokes_vector_notification_matches_stokes():
    rt = rf.read_shelve(CONFIG).rt
    ob = SpectrumVectorObserver()
    rt.add_observer_and_keep_reference(ob)
    sd = STOKES_SD
    rt.reflectance(sd, 1)
    assert len(ob.got) == 1
    spectra = ob.got[0]
    stokes = rt.stokes(sd, 1)
    both = rt.stokes_and_jacobian(sd, 1)
    assert [s.name for s in spectra] == ["stokes_I", "stokes_Q", "stokes_U"][:stokes.shape[1]]
    assert len(spectra) == rt.number_stokes
    for k, s in enumerate(spectra):
        assert s.index == 1
        assert np.array_equal(s.spectral_domain.data, sd.data)
        assert np.allclose(s.spectral_range.data, stokes[:, k])
        assert np.allclose(s.spectral_range.data_ad.jacobian, both.jacobian[:, k, :])


# Origin: plan FT3(f), DR9. The RT only builds the spectra when it has
# observers: after the observer is removed nothing is sent, and a second
# observer gets its own copy.
def test_stokes_vector_notification_registration():
    rt = rf.read_shelve(CONFIG).rt
    sd = STOKES_SD
    a, b = SpectrumVectorObserver(), SpectrumVectorObserver()
    rt.add_observer_and_keep_reference(a)
    rt.add_observer_and_keep_reference(b)
    rt.reflectance(sd, 0)
    rt.remove_observer(a)
    rt.reflectance(sd, 2)
    assert [len(a.got), len(b.got)] == [1, 2]
    assert [s.index for s in b.got[1]] == [2, 2, 2]


class PyRt(rf.RadiativeTransferImpBase):
    def __init__(self):
        super().__init__()

    def clone(self):
        return PyRt()

    def _v_number_stokes(self):
        return 1

    def _v_number_spectrometer(self):
        return 1

    def reflectance(self, sd, i, skip_jacobian=False):
        return rf.Spectrum(sd, rf.SpectralRange(np.full(sd.data.shape[0], 0.5), rf.Unit("sr^-1")))

    def stokes(self, sd, i):
        return np.full((sd.data.shape[0], 1), 0.5)

    def stokes_and_jacobian(self, sd, i):
        return rf.ArrayAd_double_2(np.full((sd.data.shape[0], 1), 0.5))


# Origin: plan FT3(f), DR9 (the pointer notification of StandardForwardModel,
# "the same pattern"). A radiance run sends the high resolution RT result,
# the interpolated one and the convolved one, the last equal to the radiance.
def test_forward_model_spectrum_notification():
    grid = rf.SampleGridSpectralDomain(SD, "Test band")
    inst = rf.IlsInstrument([rf.IdentityIls(grid)])
    fm = rf.StandardForwardModel(inst, WINDOW, PyRt(), rf.IdentitySpectrumSampling(1))
    ob = SpectrumPtrObserver()
    fm.add_observer_and_keep_reference(ob)
    fm.setup_grid()
    res = fm.radiance(0)
    assert [s.name for s in ob.got] == ["high_res_rt", "high_res_interpolated", "convolved"]
    assert all(s.index == 0 for s in ob.got)
    assert np.allclose(ob.got[0].spectral_range.data, 0.5)
    assert np.allclose(ob.got[2].spectral_range.data, res.spectral_range.data)


# --------------------------------------------------------------------------
# SampleGrid -> Ils -> Instrument (DR9, DR24)
# --------------------------------------------------------------------------

# Origin: plan FT3(f), DR9/DR24. A dispersion coefficient changed through the
# state vector of the configuration fixture reaches an observer of the
# Instrument. The sample grid notifies its observers (the Ils) before its own
# cache observers, so the innermost, the Instrument's, is told first.
def test_dispersion_change_reaches_instrument_observer():
    log = Log()
    o = rf.read_shelve(CONFIG)
    sv, inst = o.state_vector, o.instrument
    ils = inst.ils(0)
    grid = ils.sample_grid()
    keep = [Invalidated(log, "grid"), Invalidated(log, "ils"), Invalidated(log, "instrument")]
    grid.add_cache_invalidated_observer(keep[0])
    ils.add_cache_invalidated_observer(keep[1])
    inst.add_cache_invalidated_observer(keep[2])
    x = sv.state.copy()
    i = list(sv.state_vector_name).index("Instrument Dispersion A-Band Offset")
    before = grid.coefficient.value.copy()
    x[i] += 0.1
    sv.update_state(x)
    assert grid.coefficient.value[0] == pytest.approx(before[0] + 0.1)
    names = [e[1] for e in log.events]
    assert {"grid", "ils", "instrument"} <= set(names)
    assert names.index("instrument") < names.index("ils") < names.index("grid")


# Origin: plan FT3(f), DR9/DR24. The same chain with a retrievable Python
# sample grid and Python Ils: the notify_update override of the Ils (the Ils
# observes the sample grid in the IlsImpBase constructor) is called, and the
# Instrument is told after it.
def test_python_sample_grid_chain():
    log = Log()
    grid = PySampleGrid()
    ils = PyIls(grid, log)
    inst = rf.IlsInstrument([ils])
    sv = rf.StateVector()
    sv.add_observer(grid)
    c = Invalidated(log, "instrument")
    inst.add_cache_invalidated_observer(c)
    sv.update_state(np.array([1.5]))
    assert log.kinds() == ["ils notified", "invalidate"]
    assert grid.coefficient.value[0] == 1.5


# Origin: plan FT3(f), DR9/DR24, bug 109. The typed observers of the
# chain (ObserverSampleGrid, ObserverIls, ObserverInstrument) are not
# directors: a Python subclass compiles, registers and is never called. The
# plan keeps the chain "so a registered class can be told the instrument
# changed", which is only possible for a C++ class or through the cache observer.
@pytest.mark.xfail(strict=True, reason="bug 109: Observer<Instrument> and the Observers of Ils and SampleGrid "
                   "are not directors, a Python override of notify_update is never called")
@pytest.mark.parametrize("which", ["instrument", "ils", "sample grid"])
def test_python_typed_observer_of_the_chain_is_called(which):
    log = Log()
    grid = sst.disp()
    ils = rf.IlsGrating(grid, sst.ils_linear_table())
    inst = rf.IlsInstrument([ils])

    class Watch(rf.ObserverInstrument if which == "instrument" else rf.ObserverIls if which == "ils" else rf.ObserverSampleGrid):
        def notify_update(self, obj):
            log("typed", which)

    w = Watch()
    {"instrument": inst, "ils": ils, "sample grid": grid}[which].add_observer(w)
    grid.update_sub_state(rf.ArrayAd_double_1(np.array([12870.0, 0.2])), np.zeros((0, 0)))
    assert log.events == [("typed", which)]
