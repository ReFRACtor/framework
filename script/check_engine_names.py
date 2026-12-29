#!/usr/bin/env python
"""Fail if class code names Boost.Serialization directly.

    script/check_engine_names.py [--root DIR] [--dirs D1,D2] [--allow FILE]...

Class code reaches the serialization library through the project's macros
(FP_SERIALIZABLE, FP_BASE_OBJECT_NVP, FP_NVP_, ...), so a
change of engine, or of how serialize() bodies are written, is a change to
one layer. This script lists every use of boost::serialization,
boost::archive, BOOST_SERIALIZATION_ or BOOST_CLASS_ in the .h and .cc files
under the directories (comments don't count) outside ALLOWED, the engine
layer, and exits non-zero if there are any. The .sample files are copies of
files checked here and are skipped.

ALLOWED below is framework's list, one line of reason each (the script is
cxx-python-skeleton's, which has its own). --allow (a path
relative to --root, or just a file name, repeatable) replaces it.
"""

import argparse
import re
import sys
from pathlib import Path

# File name (or path relative to the root) -> why it names Boost.
ALLOWED = {
    "generic_object.h": "defines the FP_SERIALIZABLE* and EXPORT macros",
    "fp_serialize_support.h": "defines FP_NVP, FP_IMPLEMENT and the other macros for .cc files",
    "blitz_array_serialize_support.h": "the Blitz array serializers",
    "blitz_array_serialize_support.cc": "the Blitz array serializers",
    "boost_rational_serialize_support.h": "the serializer of boost::rational",
    "boost_rational_serialize_support.cc": "the serializer of boost::rational",
    "golden_archive.cc": "test support that reads and writes archives directly",
    "blitz_array_serialize_support_test.cc": "test that reads and writes archives directly",
    "serialize_all_instances_implementation.cc": "a test class with serialize() defined in the class",
    "observer_test.cc": "test classes with serialize(), save() and load() defined in the class",
}

PATTERN = re.compile(
    r"boost::serialization|boost::archive|BOOST_SERIALIZATION_|BOOST_CLASS_"
)
SUFFIXES = {".h", ".cc"}


def strip_comments(text):
    """The text with // and /* */ comments blanked (line structure kept)."""

    def blank(m):
        return re.sub(r"[^\n]", " ", m.group(0))

    text = re.sub(r"/\*.*?\*/", blank, text, flags=re.DOTALL)
    return re.sub(r"//[^\n]*", blank, text)


def check(root, dirs, allowed):
    bad = []
    for d in dirs:
        for f in sorted((root / d).rglob("*")):
            if f.suffix not in SUFFIXES or not f.is_file():
                continue
            if f.name in allowed or str(f.relative_to(root)) in allowed:
                continue
            for i, line in enumerate(strip_comments(f.read_text()).splitlines(), 1):
                m = PATTERN.search(line)
                if m:
                    bad.append(f"{f.relative_to(root)}:{i}: {m.group(0)}")
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument(
        "--root",
        default=str(Path(__file__).resolve().parent.parent),
        help="the repository (default: the one this script is in)",
    )
    ap.add_argument(
        "--dirs",
        default="lib",
        help="comma separated, relative to root",
    )
    ap.add_argument(
        "--allow",
        action="append",
        default=[],
        help="allowed file (replaces the table at the top of the script when given)",
    )
    args = ap.parse_args()
    for d in args.dirs.split(","):
        if not (Path(args.root) / d).is_dir():
            ap.error(f"no directory {d} in {args.root}")
    allowed = set(args.allow) if args.allow else set(ALLOWED)
    bad = check(Path(args.root), args.dirs.split(","), allowed)
    if bad:
        print("Class code names the serialization engine directly; use the macros")
        print("(or, for engine code, add the file to ALLOWED with a reason):")
        print("\n".join(bad))
        return 1
    print("check_engine_names: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
