#!/usr/bin/env python3
"""Writes the golden shelves, the part of the golden archives
(lib/Implementation/golden_archive.h) written through the Python bindings:
an archive holding Python subclass objects (director serialization) and a
.json shelf of a C++ object. python/tests/swig_shelve_test.py reads them
back and compares.

    write_golden_shelves.py [<output directory>]

The default directory is test/unit/data/expected/golden_archive/python in
this source tree. Run it in an environment where refractor.framework is
the build being checked (e.g. after ninja install), and only for an
intended change; commit the files with the change."""

import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
top = os.path.realpath(os.path.join(here, "../../.."))
# The objects come from python/tests/test_support, so the pickle of the
# Python subclass names the module the tests import
sys.path.insert(0, os.path.join(top, "python", "tests"))

from refractor.framework import have_jsonpickle, write_shelve
from test_support.golden_director import golden_shelve_objects


def main():
    outdir = (sys.argv[1] if len(sys.argv) > 1 else
              os.path.join(top, "test/unit/data/expected/golden_archive/python"))
    os.makedirs(outdir, exist_ok=True)
    for name, obj in golden_shelve_objects().items():
        if name.endswith(".json") and not have_jsonpickle:
            print(f"Skipping {name}: jsonpickle isn't installed")
            continue
        f = os.path.join(outdir, name)
        write_shelve(f, obj)
        print(f"Wrote {f}")
    # The director shelf holds a pickle of the Python subclass, whose bytes
    # depend on the Python version: the tests compare it byte for byte only
    # under this one.
    f = os.path.join(outdir, "PYTHON_VERSION")
    with open(f, "w") as fh:
        print(f"{sys.version_info.major}.{sys.version_info.minor}", file=fh)
    print(f"Wrote {f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
