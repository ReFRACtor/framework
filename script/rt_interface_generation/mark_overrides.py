#!/usr/bin/env python
"""Write ``override`` on the methods of generated headers that override one.

    mark_overrides.py <directory of the generated headers>

The scripts that write the LIDORT and VLIDORT classes don't know which methods
the abstract classes have: those are what the two codes have in common, which
only create_spurr_ms_abstract_interface.py works out. So this runs last, on all
the headers together: a method whose signature is a virtual one of a base class
of its class gets ``override`` (and loses a ``virtual``).
"""

import argparse
import re
from pathlib import Path

CLASS = re.compile(r"^class (\w+)(?: : public (?:virtual )?(\w+))?.*\{$")
METHOD = re.compile(r"^(\s+)(virtual )?(?!return\b|if\b|for\b)([\w:<>,&* ]+?[ &*]\w+\([^()]*\)(?: const)?)( = 0;| \{)$")


def signature_key(signature):
    """The signature without the names of its parameters, which may differ."""
    start = signature.index("(")
    parameters = re.sub(r"\w+(?=[,)])", "", signature[start:])
    return signature[:start] + parameters


def mark_overrides(texts):
    """The texts of the headers with ``override`` added, in the same order."""
    base = {}
    virtual = {}
    for text in texts:
        name = None
        for line in text.split("\n"):
            if m := CLASS.match(line):
                name = m[1]
                base[name] = m[2]
                virtual[name] = set()
            elif name and (m := METHOD.match(line)) and m[2]:
                virtual[name].add(signature_key(m[3]))

    def overrides(name, signature):
        key = signature_key(signature)
        name = base.get(name)
        while name:
            if key in virtual.get(name, ()):
                return True
            name = base.get(name)
        return False

    res = []
    for text in texts:
        name = None
        lines = text.split("\n")
        for i, line in enumerate(lines):
            if m := CLASS.match(line):
                name = m[1]
            elif name and (m := METHOD.match(line)) and overrides(name, m[3]):
                lines[i] = f"{m[1]}{m[3]} override{m[4]}"
        res.append("\n".join(lines))
    return res


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Write override in the generated headers")
    parser.add_argument("directory", help="Directory of the generated headers")
    args = parser.parse_args()
    files = sorted(Path(args.directory).glob("*.h"))
    for f, text in zip(files, mark_overrides([f.read_text() for f in files]), strict=True):
        f.write_text(text)
