#!/usr/bin/env python3
"""Compare the functions of the SWIG director classes with the virtual
functions of their C++ headers, both ways. A difference that isn't in the
lists below fails.

A director routes a call from C++ to a Python override only through a
virtual function that SWIG knows.

declared: functions that a class's .i file lists but the header (or a base
class's) doesn't make virtual. The function is wrapped, and a Python
subclass may define it, but C++ callers never reach the Python version.

routed: virtual functions of the header or a base class's that the director
SWIG generated has no function for. A Python override is never called from
C++, and calling the base version may end in RecursionError. This part
reads the generated *_wrap.h files, so it needs a build directory. SWIG's
class has the functions it inherits from the .i files of the base classes,
which a reading of one .i file misses.

defaults: a routed function that a Python subclass doesn't override must
reach the C++ version. SWIG does this (the "upcall" in the wrapper) only for
a function declared in the .i file of a class that is itself a director; for
one inherited from another class, the C++ version calls the director again,
without end (RecursionError). This part imports refractor.framework_swig, so
it needs the installed package.

The first two are textual and by name (not by overload). Directors on templates
(Observer<...>, SubStateVectorArray<...>) are left out. A reported name is a
lead, not a proof: read the header.

This goes when nanobind's trampolines replace the directors (F5 step 4),
with geocal's check_trampoline_overrides.py in its place.

Usage: script/director_virtual_check.py [--build DIR] [source dir]
  --build DIR  also do the "routed" and "defaults" parts, with the wrappers
               of this build and the package installed from it
Exit status 1 if anything is reported, or if a listed name isn't found.
"""

import argparse
import re
import sys
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--build", type=Path)
parser.add_argument("source", nargs="?", type=Path, default=Path(__file__).resolve().parent.parent)
args = parser.parse_args()
ROOT = args.source
LIB = ROOT / "lib"

# Known differences: name -> (classes, or None for any class; the reason).
INIT = "called by the Python subclass's constructor, not from C++"
DECLARED_OK = {
    "init": (None, INIT),
    "notify_spectrum_update": ({"StandardForwardModel"}, "a helper that Python calls; nothing overrides it"),
    "apply": ({"SpectralWindow"}, "applies grid_indexes, which is the virtual one"),
    "apply_raman_effect": ({"RamanSiorisEffect"}, "the calculation, called by apply_effect, the virtual one"),
    "sample_grid": ({"IlsImpBase"}, "the object given to the constructor"),
    "name": ({"DirectorExample"}, "a plain accessor"),
    "value_to_add": ({"DirectorExample"}, "a plain accessor"),
}
GRIDS = "a size taken from the grids, which are routed"
ROUTED_OK = {
    # Only residual, jacobian and what they use is meant to be overridden:
    # the cost functions, counters and messages work from those
    "NLLSMaxAPosteriori": ({"NLLSMaxAPosteriori"}, "any function of it (see above)"),
    "print": (None, "Python classes override desc, which print writes"),
    "desc": (None, "has a default; not in the .i file of a class that has no text of its own"),
    "subobject_list": (None, "a Python class lists its own objects through the attribute"),
    "sub_state_identifier": (None, "read from Python only (creator/retrieval.py), where the override is found"),
    "sub_state_vector_values": (None, "the coefficients, which the C++ base holds"),
    "copy_if_stateful": (None, "a Python mapping is shared by the objects given it, as before; give each its own if it keeps a state"),
    "stacked_pixel_range": (None, "calculated from spectral_domain, which is routed"),
    "reflectance": ({"RadiativeTransferImpBase"},
                    "nodirector on purpose: the .i file gives the name to reflectance_ptr, which is routed"),
    "number_broadener_vmr": ({"Absco"}, GRIDS),
    "number_layer": ({"Absco"}, GRIDS),
    "number_temperature": ({"Absco"}, GRIDS),
    "total_aod": ({"AerosolExtinctionImpBase"}, "the sum over extinction_for_layer, which is routed"),
    "gas_number_density_level": ({"AbsorberXSec"}, "calculated from the pressure, temperature and VMR objects"),
    "total_air_number_density_level": ({"AbsorberXSec"}, "as gas_number_density_level"),
    "apply_spectrum_corrections": ({"StandardForwardModel"}, "a step of radiance, which is routed"),
    "name": ({"StateMapping"}, "C++ uses the base's name for a Python mapping; waits for the trampolines"),
}

# Names a director .i lists that are not member functions to check
IGNORE = {
    "print_to_string", "print_parent", "desc", "operator",
}


def strip_comments(s):
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.DOTALL)
    return re.sub(r"//[^\n]*", "", s)


def class_body(text, name):
    """The text between the braces of 'class name ... {', or None, and the
    base list"""
    m = re.search(r"\bclass\s+" + re.escape(name) + r"\b\s*(:[^{;]*)?\{", text)
    if not m:
        return None, None
    i = m.end()
    depth = 1
    j = i
    while j < len(text) and depth:
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
        j += 1
    return text[i:j - 1], (m.group(1) or "")


def drop_nested_bodies(body):
    """Remove inline function bodies and %pythoncode blocks, so only
    declarations are left at the top level"""
    body = re.sub(r"%pythoncode\s*%?\{.*?%?\}", "", body, flags=re.DOTALL)
    out = []
    depth = 0
    for c in body:
        if c == "{":
            depth += 1
            if depth == 1:
                out.append(";")
            continue
        if c == "}":
            depth -= 1
            continue
        if depth == 0:
            out.append(c)
    return "".join(out)


def i_functions(body):
    body = drop_nested_bodies(body)
    names = set()
    # an attribute macro is a function only if it says virtual (or abstract)
    for m in re.finditer(r"%(python_attribute\w*)\(\s*(\w+)\s*,([^;]*?)\)\s*;?", body):
        if "virtual" in m.group(3) or "abstract" in m.group(1) or "virtual" in m.group(1):
            names.add(m.group(2))
    # other % macros (%pickle_serialization, %sub_state_virtual_func) are not
    body = re.sub(r"%\w+\([^;]*?\)\s*;?", ";", body)
    for m in re.finditer(r"([~\w]+)\s*\([^;]*\)\s*(const)?\s*(=\s*0)?\s*;", body):
        names.add(m.group(1))
    return names


HEADERS = {}


def header_for(cls):
    """The header that declares class cls, or None"""
    if not HEADERS:
        for h in LIB.rglob("*.h"):
            try:
                t = strip_comments(h.read_text(errors="replace"))
            except OSError:
                continue
            for m in re.finditer(r"\bclass\s+(\w+)\b\s*(:[^{;]*)?\{", t):
                HEADERS.setdefault(m.group(1), (h, t))
    return HEADERS.get(cls)


def virtual_names(cls, seen=None):
    """Function names declared virtual in cls's header class and its
    bases"""
    seen = seen if seen is not None else set()
    if cls in seen:
        return set()
    seen.add(cls)
    hv = header_for(cls)
    if hv is None:
        return set()
    _, text = hv
    body, bases = class_body(text, cls)
    if body is None:
        return set()
    names = set()
    for m in re.finditer(r"\bvirtual\b[^;{(]*?([~\w]+)\s*\(", body):
        names.add(m.group(1))
    # a template base (SubStateVectorArray<Observation>) derives from its
    # argument, so both are searched
    # but Observer<Pressure> doesn't derive from Pressure
    bases = re.sub(r"\b(Observer|Observable)<[^,{]*", r"\1", bases)
    for b in re.findall(r"\b(?!public|protected|private|virtual)(\w+)\b", bases):
        names |= virtual_names(b, seen)
    return names


def allowed(table, name, cls, used):
    if table is ROUTED_OK and cls == "NLLSMaxAPosteriori":
        used.add(cls)
        return True
    if name not in table:
        return False
    classes, _ = table[name]
    if classes is not None and cls not in classes:
        return False
    used.add(name)
    return True


def check_declared(used):
    bad = []
    count = 0
    for ifile in sorted(LIB.rglob("*.i")):
        text = strip_comments(ifile.read_text(errors="replace"))
        for m in re.finditer(r'%feature\("director"\)\s+([\w:<>, ]+?)\s*;', text):
            cls = m.group(1).split("::")[-1].strip()
            if "<" in m.group(1):
                continue
            where = f"{ifile.relative_to(ROOT)}: {cls}"
            body, _ = class_body(text, cls)
            if body is None:
                bad.append(f"{where}: no class declaration in the .i file")
                continue
            if header_for(cls) is None:
                bad.append(f"{where}: no header found")
                continue
            count += 1
            for n in sorted(i_functions(body) - virtual_names(cls) - IGNORE):
                if n == cls or n.startswith(("~", "_")) or allowed(DECLARED_OK, n, cls, used):
                    continue
                bad.append(f"{where}: {n} is not virtual in {header_for(cls)[0].relative_to(ROOT)}")
    return count, bad


def check_routed(wrap_dir, used):
    bad = []
    count = 0
    for h in sorted(wrap_dir.glob("*_wrap.h")):
        for m in re.finditer(r"^class SwigDirector_\w+ : public ([^\n]*), public Swig::Director \{(.*?)"
                             r"Internal director utilities", h.read_text(errors="replace"), re.DOTALL | re.MULTILINE):
            cls = m.group(1).split("::")[-1]
            if "<" in m.group(1):
                continue
            if header_for(cls) is None:
                bad.append(f"{cls}: no header found")
                continue
            count += 1
            routed = set(re.findall(r"\bvirtual\b[^;(]*?([~\w]+)\s*\(", m.group(2)))
            for n in sorted(virtual_names(cls) - routed):
                if n.startswith("~") or allowed(ROUTED_OK, n, cls, used):
                    continue
                bad.append(f"{cls}: {n} is virtual in C++, the director in {h.name} doesn't have it")
    if not count:
        bad.append(f"no directors found in {wrap_dir}")
    return count, bad


# Routed functions without a C++ version, so a Python subclass has its own
NO_DEFAULT = {
    ("SpectrumEffectImpBase", "_v_name"),
}


def python_classes():
    import importlib
    import pkgutil
    pkg = importlib.import_module("refractor.framework_swig")
    res = {}
    for m in pkgutil.iter_modules(pkg.__path__):
        mod = importlib.import_module(f"{pkg.__name__}.{m.name}")
        res.update({v.__name__: v for v in vars(mod).values() if isinstance(v, type)})
    return res


def check_defaults(wrap_dir):
    bad = []
    count = 0
    upcall = set()
    methods = set()
    for f in sorted(wrap_dir.glob("*_wrap.cxx")):
        text = f.read_text(errors="replace")
        for m in re.finditer(r"^SWIGINTERN PyObject \*_wrap_(\w+)\(.*?^\}", text, re.DOTALL | re.MULTILINE):
            if "upcall" in m.group(0):
                upcall.add(re.sub(r"__SWIG_\d+$", "", m.group(1)))
        for m in re.finditer(r"SwigDirector_(\w+)::\w+\([^;{]*\{.*?^\}", text, re.DOTALL | re.MULTILINE):
            methods |= {(m.group(1), n) for n in re.findall(r'swig_method_name = "(\w+)"', m.group(0))}
    classes = python_classes()
    used = set()
    for cls, name in sorted(methods):
        if cls not in classes:
            bad.append(f"{cls}: a director with no Python class")
            continue
        owner = next((k for k in classes[cls].__mro__ if name in vars(k)), None)
        # None: no Python name, so calling it from C++ is an AttributeError
        # that an override cures (reflectance_ptr)
        if owner is None or f"{owner.__name__}_{name}" in upcall:
            count += 1
        elif (cls, name) in NO_DEFAULT:
            used.add((cls, name))
        else:
            bad.append(f"{cls}: the C++ version of {name} calls itself without end; "
                       f"declare it in the class's .i file (it is in {owner.__name__}'s)")
    bad += [f"NO_DEFAULT: {c}.{n} isn't needed any more" for c, n in sorted(NO_DEFAULT - used)]
    if not count:
        bad.append("no director functions found")
    return count, bad


def main():
    used = set()
    count, bad = check_declared(used)
    bad += [f"DECLARED_OK: {n} isn't needed any more" for n in sorted(set(DECLARED_OK) - used)]
    text = f"{count} director classes: the declared functions are virtual"
    if args.build:
        used = set()
        count, more = check_routed(args.build / "bindings/python/swig", used)
        more += [f"ROUTED_OK: {n} isn't needed any more" for n in sorted(set(ROUTED_OK) - used)]
        bad += more
        text += f"; {count} generated ones have the virtual functions"
        count, more = check_defaults(args.build / "bindings/python/swig")
        bad += more
        text += f"; {count} functions have a C++ version or none to reach"
    for b in bad:
        print(b)
    print(f"FAILED: {len(bad)} differences" if bad else text)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
