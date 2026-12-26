#!/usr/bin/env python3
"""Active code never uses heritage code (plan F1 step 2c).

lib/Heritage and python/refractor/framework/heritage hold code that is kept
for history or compatibility. This looks for an #include, %include, %import
or %base_import of a file of lib/Heritage in the rest of lib/, and for an
import of the heritage subpackage in the rest of the Python package. lib/Lua
is the exception: the Lua configuration builds the old solver.

    check_heritage_includes.py [<top of a source tree>]

Prints each use and exits with status 1 if there are any."""

import os
import re
import sys

CXX_USE = re.compile(r'^\s*(?:#\s*include|%include|%import)\s+["<]([\w./]+)[">]|^\s*%base_import\((\w+)\)')
PY_USE = re.compile(r"^\s*(?:from|import)\b.*\bheritage\b")


def source_files(top, suffixes, skip):
    for d, dirs, files in os.walk(top):
        dirs[:] = [i for i in dirs if os.path.join(d, i) not in skip and i != "__pycache__"]
        yield from (os.path.join(d, f) for f in sorted(files) if f.endswith(suffixes))


def uses(fname, is_use):
    with open(fname, encoding="utf-8", errors="replace") as fh:
        for i, line in enumerate(fh, 1):
            if is_use(line):
                yield f"{fname}:{i}: {line.strip()}"


def main():
    top = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    os.chdir(top)
    heritage = {f for f in os.listdir("lib/Heritage") if f.endswith((".h", ".i"))}

    def cxx_use(line):
        m = CXX_USE.match(line)
        return m and (os.path.basename(m[1]) if m[1] else m[2] + ".i") in heritage

    found = []
    for f in source_files("lib", (".h", ".cc", ".i"), {"lib/Heritage", "lib/Lua"}):
        found += uses(f, cxx_use)
    package = "python/refractor/framework"
    for f in source_files(package, (".py",), {package + "/heritage"}):
        found += uses(f, PY_USE.match)
    print("\n".join(found) if found else f"ok: no use of the {len(heritage)} heritage headers and .i files in active code")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
