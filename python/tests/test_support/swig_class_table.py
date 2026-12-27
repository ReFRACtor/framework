# Generates the table of wrapped classes from the SWIG interface files
# (lib/**/*.i), so it can't go stale: every class defined in a .i file with
# the %python_attribute names declared in its body (and in %extend blocks),
# and every %template(vector_*) instantiation.
#
# Used by python/tests/swig_smoke_test.py and swig_vector_test.py. After F5
# deletes the .i files the list is frozen as a committed file (plan FT3(d)).
import os
import re

_LIB = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..", "..", "lib")
)

_ATTR = re.compile(r"%python_attribute(?!\w*\s*\n)(\w*)\(\s*(\w+)\s*,")
_CLASS = re.compile(r"\b(?:class|struct)\s+(\w+)\s*(?::[^;{}]*)?\{")
_EXTEND = re.compile(r"%extend\s+(?:\w+::)*(\w+)\s*\{")
_RENAME = re.compile(r"%rename\(\s*(\w+)\s*\)\s*(?:\w+::)*(\w+)\s*;")
_TEMPLATE_PREFIX = re.compile(r"template\s*<[^<>]*>\s*$")
_TEMPLATE = re.compile(r"%template\s*\(\s*(\w+)\s*\)\s*([^;]+);")


def _strip_comments(text):
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    return re.sub(r"//[^\n]*", "", text)


def _match_brace(text, start):
    """text[start] is '{'; return the index of the matching '}'"""
    depth = 0
    for i in range(start, len(text)):
        c = text[i]
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return i
    return len(text) - 1


_ACCESS = re.compile(r"\b(public|protected|private)\s*:")


def _public_constructors(name, body):
    """Number of constructors declared in a public section of a class body"""
    n = 0
    for m in re.finditer(r"(?<![~\w])" + re.escape(name) + r"\s*\(", body):
        labels = _ACCESS.findall(body[:m.start()])
        if labels and labels[-1] != "public":
            continue
        # a constructor starts a statement, not a call or a declaration of
        # a function that returns the class
        before = body[:m.start()].rstrip()
        if before and before[-1] not in ";{}:" and not before.endswith("explicit"):
            continue
        n += 1
    return n


def _attributes(body):
    """(name, protected) of each %python_attribute in a class body;
    protected is True after a protected: or private: label"""
    res = []
    for m in _ATTR.finditer(body):
        labels = _ACCESS.findall(body[:m.start()])
        res.append((m.group(2), bool(labels) and labels[-1] != "public"))
    return res


def interface_files():
    res = []
    for d, _, files in os.walk(_LIB):
        for f in files:
            if f.endswith(".i"):
                res.append(os.path.join(d, f))
    return sorted(res)


def _scan(text, classes, where):
    """Fill classes: name -> {"attributes": [...], "files": [...]}"""
    renames = {m.group(2): m.group(1) for m in _RENAME.finditer(text)}
    for m in _CLASS.finditer(text):
        name = m.group(1)
        # skip "class X;" style and "template <class T>" parameters
        end = _match_brace(text, m.end() - 1)
        body = text[m.end():end]
        name = renames.get(name, name)
        e = classes.setdefault(name, {"attributes": [], "files": [], "pickle": False, "template": False, "protected": [], "constructors": 0})
        if _TEMPLATE_PREFIX.search(text[:m.start()]):
            e["template"] = True
        if where not in e["files"]:
            e["files"].append(where)
        if "%pickle_serialization" in body:
            e["pickle"] = True
        # a struct has public members by default
        text_body = ("public: " + body) if m.group(0).startswith("struct") else body
        e["constructors"] = e.get("constructors", 0) + _public_constructors(name, text_body)
        # the attributes of nested classes are found when the nested class
        # is matched itself; remove them from the outer body is not needed
        # since names are unique enough and the check is by name
        for a, prot in _attributes(body):
            if a not in e["attributes"]:
                e["attributes"].append(a)
            if prot and a not in e["protected"]:
                e["protected"].append(a)
    for m in _EXTEND.finditer(text):
        name = renames.get(m.group(1), m.group(1))
        end = _match_brace(text, m.end() - 1)
        e = classes.setdefault(name, {"attributes": [], "files": [], "pickle": False, "template": False, "protected": [], "constructors": 0})
        for a, prot in _attributes(text[m.end():end]):
            if a not in e["attributes"]:
                e["attributes"].append(a)
            if prot and a not in e["protected"]:
                e["protected"].append(a)


def swig_classes():
    """dict python class name -> {"attributes": [names], "files": [paths],
    "pickle": has %pickle_serialization, "template": a class template,
    "protected": attributes declared in a protected section,
    "constructors": number of constructors declared in a public section} for
    every class defined in the .i files"""
    classes = {}
    for f in interface_files():
        with open(f) as fh:
            text = _strip_comments(fh.read())
        # The macro definitions in a .i file (%define ... %enddef) aren't
        # classes
        text = re.sub(r"%define.*?%enddef", "", text, flags=re.S)
        _scan(text, classes, os.path.relpath(f, _LIB))
    return classes


def swig_vector_templates():
    """dict python name -> C++ type for each %template(vector_*)"""
    res = {}
    for f in interface_files():
        with open(f) as fh:
            text = _strip_comments(fh.read())
        for m in _TEMPLATE.finditer(text):
            if m.group(1).startswith("vector_"):
                res[m.group(1)] = " ".join(m.group(2).split())
    return res
