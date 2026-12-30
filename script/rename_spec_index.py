#!/usr/bin/env python
"""Rename spec_index to sensor_index in framework's sources.

The index of a sensor (a band, a channel) had two names. This changes
spec_index, Spec_index and SPEC_INDEX, also as part of a longer name, to
sensor_index, Sensor_index and SENSOR_INDEX, in the files git tracks below
the directories given (default: lib, python, bindings, input, doc and test).

It is for a branch made before the rename too: commit, run it on the branch,
format the C++ files it lists (script/format.sh), commit, and then merge.
Running it a second time changes nothing.

Two members are in archives by this name. They keep it there, so old
archives can be read.

A file that already uses both names is listed, since a function in it could
end up with two parameters or variables of the same name: read those (the
compiler finds the rest).

  script/rename_spec_index.py [--check] [directory or file ...]

--check changes nothing, and exits with 1 if there is something to rename.
"""
import argparse
import re
import subprocess
import sys

DIRECTORIES = ["lib", "python", "bindings", "input", "doc", "test"]
SUFFIXES = (".h", ".cc", ".i", ".py", ".lua", ".F90", ".f90", ".txt", ".md", ".in", ".dox")
# Has the old name as its input
OWN_TEST = "python/tests/rename_spec_index_test.py"
NAME = re.compile(r"(?<![A-Za-z])(spec|Spec|SPEC)(_index|_INDEX)(?![A-Za-z])")
NEW = {"spec": "sensor", "Spec": "Sensor", "SPEC": "SENSOR"}
NEW_NAME = re.compile(r"(?<![A-Za-z])[sS]ensor_index(?![A-Za-z])")
# FP_NVP(x) and FP_NVP_(x) (the member x_) name the archive's element x
ARCHIVED = re.compile(r"\bFP_NVP(_?)\(spec_index\)")
ARCHIVE_NAME = re.compile(r'"spec_index"')


def rename(text):
    """The text with the new name."""
    text = ARCHIVED.sub(r'FP_NVP2("@archived@", spec_index\1)', text)
    # The archive's name from an earlier run
    text = ARCHIVE_NAME.sub('"@archived@"', text)
    text = NAME.sub(lambda m: NEW[m.group(1)] + m.group(2), text)
    return text.replace("@archived@", "spec_index")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true", help="change nothing, exit with 1 if there is something to rename")
    parser.add_argument("path", nargs="*", default=DIRECTORIES)
    args = parser.parse_args()
    files = subprocess.run(["git", "ls-files", "-z", "--", *args.path], check=True, capture_output=True, text=True).stdout
    changed = []
    for name in files.split("\0"):
        if not name.endswith(SUFFIXES) or name.endswith(OWN_TEST):
            continue
        with open(name, encoding="utf-8", newline="") as f:
            old = f.read()
        new = rename(old)
        if new == old:
            continue
        changed.append(name)
        both = " (uses both names, read it)" if NEW_NAME.search(old) else ""
        print(name + both)
        if not args.check:
            with open(name, "w", encoding="utf-8", newline="") as f:
                f.write(new)
    print(f"{len(changed)} files", "to rename" if args.check else "changed")
    return 1 if args.check and changed else 0


if __name__ == "__main__":
    sys.exit(main())
