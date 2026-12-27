# The director classes of the .i files, generated at test time, and the
# committed table of what python/tests/swig_director_test.py does with each
# (plan FT3(e)).
#
# Generated: every %feature("director") in lib/**/*.i, with the Python name
# (the %template that wraps it, for an Observer<T>) and the virtual functions
# the .i file declares (the macro %sub_state_virtual_func expanded).
#
# Committed: LOSES_TRAMPOLINE (DR10: classes that lose their director in F5
# step 5a, so are not tested), MUSES_BASES (the classes refractor-muses
# subclasses, first in the order of the test), and COVERAGE (for each of the
# rest, which scenario covers it, or why it has none).
import os
import re

from test_support import swig_class_table as sct

# DR10, plan F5 step 5a: "No trampoline (13)" and the Observer of NamedSpectrum
# by reference, which is deleted.
LOSES_TRAMPOLINE = {
    "Pressure", "XSecTable", "Ils", "SampleGrid", "Absorber", "Instrument", "Level1b",
    "GenericObjectWithCloudHandling", "OutputDouble", "OutputBlitz1d", "OutputBlitz2d",
    "DirectorExample", "LuaCallback", "ObserverNamedSpectrum",
}

# The 19 bases refractor-muses subclasses (an AST scan of
# /data2/smythdata/refractor-muses/python for class definitions with an rf. base,
# plus Absco, which its test support subclasses).
MUSES_BASES = [
    "ForwardModel", "StandardForwardModel", "RadiativeTransferImpBase", "ObservationSvImpBase",
    "GenericStateImpBase", "StateMapping", "Altitude", "SpectralWindow", "SpectrumSampling",
    "RamanSiorisEffect", "AbsorberXSec", "NLLSMaxAPosteriori", "ObserverStateVector",
    "ObserverMaxAPosterioriSqrtConstraint", "ObserverPtrNamedSpectrum", "StackedRadianceMixin",
    "CacheInvalidatedObserver", "Level1bSampleCoefficient", "Absco",
]

_EXPAND = re.compile(r"%sub_state_virtual_func\(\s*\w+\s*\)")
_VIRTUAL = re.compile(r"\bvirtual\s+[^;{}]*?(~?\w+)\s*\(")


def _norm(s):
    return re.sub(r"\s+", "", s)


def _macro_virtuals(text):
    m = re.search(r"%define\s+%sub_state_virtual_func\(TYPE\)(.*?)%enddef", text, flags=re.S)
    return [x for x in _VIRTUAL.findall(m.group(1))]


def _body(text, name):
    """Body of the class `name` (template or not) in the text, or None"""
    for m in re.finditer(r"\bclass\s+" + re.escape(name) + r"\b[^;{]*\{", text):
        return text[m.end():sct._match_brace(text, m.end() - 1)]
    return None


def directors():
    """list of dict(cpp, name, file, virtuals) for every %feature("director")"""
    texts = {}
    for f in sct.interface_files():
        with open(f) as fh:
            texts[f] = sct._strip_comments(fh.read())
    ssva = [t for f, t in texts.items() if f.endswith("sub_state_vector_array.i")][0]
    macro = _macro_virtuals(ssva)
    obs_text = [t for f, t in texts.items() if f.endswith("/observer.i")][0]
    res = []
    for f, text in texts.items():
        t = re.sub(r"%define.*?%enddef", "", text, flags=re.S)
        for m in re.finditer(r'%feature\("director"\)\s*([^;]+);', t):
            cpp = " ".join(m.group(1).split())
            name = None
            virtuals = []
            if "<" in cpp:
                for tm in re.finditer(r"%template\s*\(\s*(\w+)\s*\)\s*([^;]+);", t):
                    if _norm(tm.group(2)) == _norm(cpp):
                        name = tm.group(1)
                if name is None:
                    raise AssertionError(f"no %template for the director {cpp} in {f}")
                if cpp.startswith("FullPhysics::Observer<"):
                    virtuals = ["notify_update", "notify_add", "notify_remove"]
                else:
                    virtuals = list(macro)
            else:
                name = cpp.split("::")[-1]
                body = _body(t, name)
                if body is not None:
                    virtuals = _VIRTUAL.findall(body)
                    if _EXPAND.search(body):
                        virtuals += macro
            virtuals = sorted(set(v for v in virtuals if not v.startswith("~")))
            res.append({"cpp": cpp, "name": name, "file": os.path.relpath(f, sct._LIB), "virtuals": virtuals})
    return res


def kept():
    return [d for d in directors() if d["name"] not in LOSES_TRAMPOLINE]


# For each class that keeps its trampoline: None if python/tests/
# swig_director_test.py has a scenario of the same name for it (a Python
# subclass, a C++ caller, and the generic tests), else why not. A scenario
# that is held by a strict xfail (a bug found by building it) says so in
# XFAIL_SCENARIO of that file.
COVERAGE = {
    "AbsorberVmrImpBase": None,
    "AbsorberXSec": None,
    "Absco": None,
    "AerosolExtinctionImpBase": None,
    "AerosolPropertyImpBase": None,
    "Altitude": None,
    "CacheInvalidatedObserver": None,
    "ForwardModel": None,
    "ForwardModelSpectralGrid": None,
    "GasAbsorption": (
        "no C++ caller takes a plain GasAbsorption: AbsorberAbsco, its only user, throws unless the object is an Absco. "
        "Its virtuals are called through the Absco scenario (number_broadener, broadener_name); "
        "test_gas_absorption_rejected_by_absorber_absco pins the rejection"),
    "GenericStateImpBase": None,
    "IlsFunction": None,
    "IlsImpBase": None,
    "InstrumentCorrection": None,
    "Level1bSampleCoefficient": None,
    "NLLSMaxAPosteriori": None,
    "Observation": None,
    "ObservationSvImpBase": None,
    "ObserverIterativeSolver": None,
    "ObserverMaxAPosterioriSqrtConstraint": None,
    "ObserverNamedSpectrumVector": None,
    "ObserverPtrNamedSpectrum": None,
    "ObserverStateVector": None,
    "PressureImpBase": None,
    "RadiativeTransferImpBase": None,
    "RamanSiorisEffect": None,
    "SampleGridImpBase": None,
    "SpectralWindow": None,
    "SpectrumEffectImpBase": None,
    "SpectrumSampling": None,
    "StackedRadianceMixin": None,
    "StandardForwardModel": None,
    "StateMapping": None,
    "StateVectorObserver": None,
    "SubStateVectorArrayInstrumentCorrection": None,
    "TemperatureImpBase": None,
    "XSecTableImpBase": None,
}
