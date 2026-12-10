#!/usr/bin/env python3
"""Say whether golden archives differ only in the last digits of numbers.

    script/golden_numeric_diff.py COMMITTED.xml NOW.xml
    script/golden_numeric_diff.py [DIR]

The golden archives (lib/Implementation/golden_archive.h) are binary. When
one differs, the golden_archive test writes the committed archive and the
new one as XML, NAME.committed.xml and NAME.now.xml, into
$TMPDIR/refractor_golden_archive (the default DIR), and prints the two
paths. This compares each such pair (or the two files given): the files are
split into tokens; tokens that are numbers on both sides are compared as
numbers, everything else must be identical. For each pair it prints how
many numbers differ and the largest absolute and relative difference, or
the first non-numeric difference.

A machine dependent entry (a LAPACK factorization, optical properties)
written on another machine differs in the last digits, which is fine; a
structural difference is not. Taken from geocal's script of the same name.
"""

from __future__ import annotations

import glob
import os
import re
import sys
import tempfile

TOKEN = re.compile(rb"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|[^\s<>\"=]+|[<>\"=]")
NUMBER = re.compile(rb"^[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?$")


def compare(old: bytes, new: bytes) -> tuple[int, float, float, str | None]:
    """Return (number differing, max abs diff, max rel diff, first
    structural difference or None)."""
    a = TOKEN.findall(old)
    b = TOKEN.findall(new)
    ndiff = 0
    max_abs = 0.0
    max_rel = 0.0
    for x, y in zip(a, b):
        if x == y:
            continue
        if NUMBER.match(x) and NUMBER.match(y):
            fx, fy = float(x), float(y)
            d = abs(fx - fy)
            scale = max(abs(fx), abs(fy))
            ndiff += 1
            max_abs = max(max_abs, d)
            if scale > 0:
                max_rel = max(max_rel, d / scale)
        else:
            return ndiff, max_abs, max_rel, f"{x[:200]!r} vs {y[:200]!r}"
    if len(a) != len(b):
        return ndiff, max_abs, max_rel, \
            f"different number of tokens ({len(a)} vs {len(b)})"
    return ndiff, max_abs, max_rel, None


def report(old_file: str, new_file: str) -> int:
    with open(old_file, "rb") as fh:
        old = fh.read()
    with open(new_file, "rb") as fh:
        new = fh.read()
    ndiff, max_abs, max_rel, structural = compare(old, new)
    name = os.path.basename(new_file).removesuffix(".now.xml")
    if structural:
        print(f"{name}: STRUCTURAL difference: {structural}")
        return 1
    print(f"{name}: {ndiff} numbers differ, max abs {max_abs:.3g}, "
          f"max rel {max_rel:.3g}")
    return 0


def main() -> int:
    args = sys.argv[1:]
    if len(args) == 2:
        return report(args[0], args[1])
    if len(args) > 1 or (args and args[0] in ("-h", "--help")):
        print(__doc__)
        return 2
    d = args[0] if args else os.path.join(tempfile.gettempdir(),
                                          "refractor_golden_archive")
    status = 0
    pairs = 0
    for new_file in sorted(glob.glob(os.path.join(d, "*.now.xml"))):
        old_file = new_file.removesuffix(".now.xml") + ".committed.xml"
        if not os.path.exists(old_file):
            print(f"{os.path.basename(new_file)}: no committed XML (the "
                  "committed archive didn't load)")
            status = 1
            continue
        status = max(status, report(old_file, new_file))
        pairs += 1
    if pairs == 0:
        print(f"No NAME.now.xml / NAME.committed.xml pairs in {d}")
        return 1
    return status


if __name__ == "__main__":
    sys.exit(main())
