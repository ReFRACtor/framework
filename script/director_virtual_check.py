#!/usr/bin/env python3
"""List the functions a SWIG director class declares in its .i file that
its C++ header (or the header of a base class) doesn't make virtual.

A director routes a call from C++ to a Python override only through a
virtual function. A function the .i file lists but the header declares
non-virtual is still wrapped, and a Python subclass may define it, but C++
callers of the class never reach the Python version.

The check is textual: for each %feature("director") class it takes the
names of the functions in the class's declaration in the .i file (the
%python_attribute macros count as functions of their name), and looks for
"virtual ... name(" in the class's header and, recursively, in the
headers of the base classes the header names. Templates (a director on
Observer<...>, SubStateVectorArray<...>) are reported as skipped. A
reported name is a lead, not a proof: read the header.

Usage: script/director_virtual_check.py [source dir]  (default: this repo)
Exit status 1 if anything is reported.
"""

import re
import sys
from pathlib import Path

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent
LIB = ROOT / "lib"

# Names a director .i lists that are not member functions to check
IGNORE = {
    "print_to_string", "print_parent", "desc", "operator", "clone",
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
    for b in re.findall(r"\b(?!public|protected|private|virtual)(\w+)\b", bases):
        names |= virtual_names(b, seen)
    return names


def main():
    found = 0
    for ifile in sorted(LIB.rglob("*.i")):
        text = strip_comments(ifile.read_text(errors="replace"))
        for m in re.finditer(r'%feature\("director"\)\s+([\w:<>, ]+?)\s*;', text):
            cls = m.group(1).split("::")[-1].strip()
            if "<" in m.group(1) or "<" in cls:
                print(f"{ifile.relative_to(ROOT)}: {m.group(1)}: skipped (template)")
                continue
            body, _ = class_body(text, cls)
            if body is None:
                print(f"{ifile.relative_to(ROOT)}: {cls}: no class declaration in the .i file")
                continue
            if header_for(cls) is None:
                print(f"{ifile.relative_to(ROOT)}: {cls}: no header found")
                continue
            virt = virtual_names(cls)
            missing = sorted(n for n in i_functions(body) - virt - IGNORE
                             if n != cls and not n.startswith("~") and not n.startswith("_"))
            # the functions SWIG's macros add (sub_state_virtual_func and the
            # like) are in the base class headers; what is left is a lead
            if missing:
                found += 1
                print(f"{ifile.relative_to(ROOT)}: {cls} ({header_for(cls)[0].relative_to(ROOT)}): "
                      f"not virtual in C++: {', '.join(missing)}")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
