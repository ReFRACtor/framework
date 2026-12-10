#!/usr/bin/env python
"""Write a text snapshot of the python API of refractor.framework.

    api_snapshot.py [--names] [module ...] > api.txt

With no modules, snapshots ``refractor.framework`` (which star-imports
everything from the SWIG package ``refractor.framework_swig`` and the pure
python modules). For every class and function, sorted, this writes the
kind (class with its bases, function, method, static method, property),
the signature python reports and the docstring (from Doxygen, through
SWIG), so comparing the snapshot before and after a change shows every
change to the python API: names, signatures, docstrings, class hierarchy
and properties.

--names writes only names, one line each, and nothing that depends on how
the bindings are generated: no module of a class, signature or docstring.
A class line has its bases; then every attribute it has (its own and
inherited, so where a method is defined doesn't matter) as method, static
method, class method, property (and whether it can be set) or attribute;
module functions; constants with their type. Left out: private names, the
dunder methods ``object`` has anyway, SWIG's own names (``this``,
``thisown``, ``*_swigregister``, ``cvar``) and its flat copies of static
methods (``Class_method``), so the names snapshot can be compared across
the change from SWIG to nanobind (plan F4). The full snapshot can't be: in
geocal every line of it changed with the generator.

Classes and functions the star imports bring in from outside refractor
(``from collections import defaultdict`` in a python module, say) get one
line each, ``external NAME = module.qualname``, and are not described:
they are in the namespace a user sees, but their API isn't framework's.

Run it in a build's installed environment, from the source tree:

    env -i HOME=$HOME PATH=$(dirname $(command -v pixi)):/usr/bin:/bin \\
      pixi run --manifest-path ../framework-build/pixi-env-debug bash -c \\
      'source $CONDA_PREFIX/setup_fp_env.sh; python script/api_snapshot.py --names' > api.txt

Diff the output from before and after a change to the bindings. Memory
addresses in reprs and SWIG pointer constants are replaced by 0, so the
output is the same from run to run. Adapted from geocal's
script/api_snapshot.py (its commit b60e7df9 added --names).
"""

from __future__ import annotations

import importlib
import inspect
import re
import sys
import warnings
from typing import Any

ADDR = re.compile(r"0x[0-9a-fA-F]+")
# SWIG function pointer constants, e.g. "swig_ptr: _d09435563b7f0000_p_f_..."
SWIG_PTR = re.compile(r"swig_ptr: _[0-9a-f]+_p_")


def clean(s: str) -> str:
    return SWIG_PTR.sub("swig_ptr: _0_p_", ADDR.sub("0x0", s))


def describe_callable(obj: Any) -> list[str]:
    res = []
    try:
        res.append(f"  signature: {clean(str(inspect.signature(obj)))}")
    except (TypeError, ValueError):
        pass
    if getattr(obj, "__doc__", None):
        res.append(f"  doc: {clean(repr(obj.__doc__))}")
    return res


def describe_member(name: str, obj: Any) -> list[str]:
    if isinstance(obj, property):
        res = [f" property {name}" + (" (read only)" if obj.fset is None else "")]
        if obj.__doc__:
            res.append(f"  doc: {clean(repr(obj.__doc__))}")
        return res
    if isinstance(obj, staticmethod):
        return [f" staticmethod {name}", *describe_callable(obj.__func__)]
    if isinstance(obj, classmethod):
        return [f" classmethod {name}", *describe_callable(obj.__func__)]
    if callable(obj):
        return [f" method {name}", *describe_callable(obj)]
    if isinstance(obj, (set, frozenset)):
        # A set's repr follows string hashing, which changes from run to run
        # (__abstractmethods__).
        return [f" attribute {name} = {type(obj).__name__}({sorted(map(repr, obj))})"]
    return [f" attribute {name} = {clean(repr(obj))}"]


# __firstlineno__ changes with any edit above the class, and
# __static_attributes__ lists names in the order python met them.
SKIP = {
    "__module__", "__doc__", "__dict__", "__weakref__", "__swig_destroy__",
    "__firstlineno__", "__static_attributes__",
}  # fmt: skip


def describe_class(cls: type) -> list[str]:
    bases = ", ".join(f"{b.__module__}.{b.__qualname__}" for b in cls.__bases__)
    res = [f"class {cls.__module__}.{cls.__qualname__}({bases})"]
    if cls.__doc__:
        res.append(f" doc: {clean(repr(cls.__doc__))}")
    for name in sorted(vars(cls)):
        if name in SKIP:
            continue
        res.extend(describe_member(name, vars(cls)[name]))
    return res


def external(obj: Any) -> str | None:
    """'module.qualname' for a class or function from outside refractor,
    None for one of framework's (or one that doesn't say where it is from,
    as some functions of extension modules don't)."""
    mod = getattr(obj, "__module__", None)
    if not isinstance(mod, str) or mod.split(".")[0] == "refractor":
        return None
    return f"{mod}.{getattr(obj, '__qualname__', getattr(obj, '__name__', '?'))}"


def snapshot(module_name: str) -> list[str]:
    m = importlib.import_module(module_name)
    res = [f"module {module_name}"]
    for name in sorted(vars(m)):
        if name.startswith("__"):
            continue
        obj = vars(m)[name]
        if (inspect.isclass(obj) or callable(obj)) and external(obj):
            res.append(f"external {name} = {external(obj)}")
        elif inspect.isclass(obj):
            if obj.__name__ != name:
                res.append(f"alias {name} = {obj.__module__}.{obj.__qualname__}")
                continue
            res.extend(describe_class(obj))
        elif inspect.ismodule(obj):
            res.append(f"module attribute {name} -> {obj.__name__}")
        elif callable(obj):
            res.append(f"function {name}")
            res.extend(describe_callable(obj))
        else:
            res.append(f"attribute {name} = {clean(repr(obj))[:200]}")
    return res


SWIG_NAMES = {"this", "thisown", "cvar"}
# Bookkeeping python adds to classes (3.13+, abc, annotations).
CLASS_INTERNALS = {
    "__firstlineno__", "__static_attributes__", "__abstractmethods__",
    "__slots__", "__annotations__", "__annotations_cache__",
    "__annotate_func__", "__annotate__", "__orig_bases__", "__parameters__",
}  # fmt: skip
# Dunders object has that a class overriding is part of its API.
OVERRIDES = {
    "__eq__", "__ne__", "__lt__", "__le__", "__gt__", "__ge__", "__hash__",
    "__str__", "__repr__", "__reduce__", "__reduce_ex__", "__getstate__",
    "__setstate__", "__init__", "__new__",
}  # fmt: skip


def static_lookup(cls: type, name: str) -> Any:
    """The attribute as stored in the class dict that defines it (so a
    staticmethod or property is seen as such, not called)."""
    for k in cls.__mro__:
        if name in vars(k):
            return vars(k)[name]
    return getattr(cls, name)


def member_kind(obj: Any) -> str:
    if isinstance(obj, staticmethod):
        return "staticmethod"
    if isinstance(obj, classmethod):
        return "classmethod"
    if hasattr(obj, "__set__") and hasattr(obj, "__get__") and not callable(obj):
        # property, or a property-like descriptor of the binding library.
        fset = getattr(obj, "fset", obj.__set__)
        return "property ro" if fset is None else "property rw"
    if callable(obj):
        return "method"
    return f"attribute: {type(obj).__name__}"


def keep_member(cls: type, name: str) -> bool:
    if name in SWIG_NAMES:
        return False
    if name.startswith("__") and name.endswith("__"):
        if name not in dir(object):
            return name not in SKIP and name not in CLASS_INTERNALS
        if name not in OVERRIDES:
            return False
        return static_lookup(cls, name) is not vars(object).get(name)
    return not name.startswith("_")


def names_class(cls: type) -> list[str]:
    q = cls.__qualname__
    bases = ", ".join(b.__qualname__ for b in cls.__bases__)
    res = [f"class {q}({bases})"]
    for name in sorted(dir(cls)):
        if keep_member(cls, name):
            res.append(f"{member_kind(static_lookup(cls, name))} {q}.{name}")
    return res


def names_snapshot(module_name: str) -> list[str]:
    m = importlib.import_module(module_name)
    members = {n: o for n, o in vars(m).items() if not n.startswith("_")}
    classes = {n: o for n, o in members.items() if inspect.isclass(o)}

    def flat_static(name: str) -> bool:
        # SWIG's module level copy of a static method, Class_method.
        for cname, c in classes.items():
            if name.startswith(cname + "_") and hasattr(c, name[len(cname) + 1 :]):
                return True
        return False

    res = []
    for name in sorted(members):
        obj = members[name]
        if name in SWIG_NAMES or name.endswith("_swigregister"):
            continue
        if (inspect.isclass(obj) or callable(obj)) and external(obj):
            res.append(f"external {name} = {external(obj)}")
        elif inspect.isclass(obj):
            if obj.__name__ != name:
                res.append(f"alias {name} = {obj.__qualname__}")
            else:
                res.extend(names_class(obj))
        elif inspect.ismodule(obj):
            continue
        elif callable(obj):
            if not flat_static(name):
                res.append(f"function {name}")
        else:
            res.append(f"constant {name}: {type(obj).__name__}")
    return res


def main(argv: list[str]) -> int:
    args = argv[1:]
    if args and args[0] in ("-h", "--help"):
        print(__doc__, file=sys.stderr)
        return 0
    names = "--names" in args
    args = [a for a in args if a != "--names"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for module_name in args or ["refractor.framework"]:
            if names:
                print("\n".join(names_snapshot(module_name)))
            else:
                print("\n".join(snapshot(module_name)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
