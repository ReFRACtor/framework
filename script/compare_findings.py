#!/usr/bin/env python
"""Compare compiler warnings or lint findings with a recorded baseline.

    compare_findings.py extract LOG ... > findings.txt
    compare_findings.py compare BASELINE LOG ...

"extract" reads build, ruff or clang-tidy logs and writes one line per
distinct finding, "COUNT<tab>FILE: warning: MESSAGE" (or "FILE: CODE
MESSAGE" for ruff), sorted. COUNT is the number of distinct places in FILE
with that message. Line and column numbers are left out, so editing a file
doesn't make its old findings look new. Paths are made relative to the
source tree, paths in a pixi or conda environment become "<env>/...", and
paths in a build directory of the build area (build_area.sh) become
"<build>/...", so build directories and environments can be compared with each
other.

It reads three formats:
  * gcc and clang (and clang-tidy): "FILE:LINE:COL: warning: MESSAGE";
  * gfortran, which puts the place and the message on different lines:
    "FILE:LINE:COL:", the source line, then "Warning: MESSAGE";
  * ruff check --output-format=concise: "FILE:LINE:COL: CODE MESSAGE".

"compare" does the same for the logs and reports every finding that is in
the logs more often than in BASELINE (a file written by "extract"). It
exits 1 if there are any, 0 otherwise, and also says how many baseline
findings are gone (so the baseline can be updated: a gone finding left in
the baseline would let a new one of the same kind in unnoticed).

geocal's version has a list of directories where any warning is new,
baseline or not (its own code, clean since its Phase 2). framework starts
with about 10,000 warnings in its own code (F0, 2026-12-09), so ZERO_TOLERANCE
is empty: F1 step 3 adds each directory once it is clean.

Used by script/check_all.sh for compiler warnings and ruff findings.
Adapted from geocal's script/compare_findings.py.
"""

from __future__ import annotations

import collections
import functools
import os
import re
import subprocess
import sys

FINDING = re.compile(r"^(?P<file>[^\s:][^:]*):\d+:\d+: warning: (?P<msg>.*)$")
# gfortran: the place on a line of its own, the message a few lines later.
FORTRAN_PLACE = re.compile(r"^(?P<file>[^\s:][^:]*\.(?:[fF](?:90|95|03|08)?|for)):\d+:\d+(?:-\d+)?:$")
FORTRAN_WARNING = re.compile(r"^Warning: (?P<msg>.*)$")
RUFF = re.compile(r"^(?P<file>[^\s:][^:]*):\d+:\d+: (?P<code>[A-Z]+[0-9]+) (?P<msg>.*)$")
ESC = re.compile(r"\x1b\[[0-9;]*m")
ENV = re.compile(r"^.*/(?:\.pixi/envs/[^/]+|envs/[^/]+)/")
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BUILD_AREA = subprocess.run(
    [os.path.join(SCRIPT_DIR, "build_area.sh")], capture_output=True, text=True, check=True
).stdout.strip()
BUILD = re.compile(rf"^(?:{re.escape(BUILD_AREA)}|.*/framework-build)/build[^/]*/")
# The source tree as given (it may be reached through a link, e.g.
# ../framework) and with the links resolved.
SRCDIRS = tuple(
    dict.fromkeys(
        [os.path.dirname(SCRIPT_DIR), os.path.realpath(os.path.dirname(SCRIPT_DIR))]
    )
)
# Directories where any warning counts as new, baseline or not. Empty until
# F1 step 3 makes framework's code clean (see the docstring).
ZERO_TOLERANCE: tuple[str, ...] = ()


@functools.cache
def normalize(fname: str) -> str:
    m = ENV.match(fname)
    if m:
        return "<env>/" + fname[m.end() :]
    m = BUILD.match(fname)
    if m:
        return "<build>/" + fname[m.end() :]
    f = os.path.normpath(fname)
    if os.path.isabs(f) and os.path.exists(f):
        f = os.path.realpath(f)
    # Paths in the logs are absolute (CMake gives the compiler absolute
    # paths), relative to the build directory (../../refractor-framework/...),
    # or relative to the source tree (ruff's). Strip the source tree: a whole
    # leading directory, never a match inside the path (the tree may be
    # reached as .../framework, and python/refractor/framework/ is in it).
    for p in SRCDIRS:
        if f.startswith(p + "/"):
            return f[len(p) + 1 :]
    if not os.path.isabs(f):
        parts = f.split("/")
        while parts and parts[0] == "..":
            parts.pop(0)
        if len(parts) > 1 and parts[0] in {os.path.basename(s) for s in SRCDIRS} \
           and len(parts) < len(f.split("/")):
            return "/".join(parts[1:])
    return f


def extract(logs: list[str]) -> collections.Counter[str]:
    res: collections.Counter[str] = collections.Counter()
    seen: set[str] = set()

    def add(place: str, fname: str, key: str) -> None:
        # A header warning is printed once per file that includes it; count
        # each place once.
        if (place, key) in seen:
            return
        seen.add((place, key))
        res[f"{normalize(fname)}: {key}"] += 1

    for log in logs:
        fortran_place = None
        with open(log, errors="replace") as fh:
            for line in fh:
                line = ESC.sub("", line.rstrip("\n"))
                m = FINDING.match(line)
                if m:
                    add(line.rsplit(": warning:", 1)[0], m["file"], f"warning: {m['msg']}")
                    continue
                m = RUFF.match(line)
                if m:
                    add(line.split(": ", 1)[0], m["file"], f"{m['code']} {m['msg']}")
                    continue
                m = FORTRAN_PLACE.match(line)
                if m:
                    fortran_place = (line, m["file"])
                    continue
                m = FORTRAN_WARNING.match(line)
                if m and fortran_place:
                    add(fortran_place[0], fortran_place[1], f"warning: {m['msg']}")
                    fortran_place = None
    return res


def read_baseline(fname: str) -> collections.Counter[str]:
    res: collections.Counter[str] = collections.Counter()
    with open(fname) as fh:
        for line in fh:
            if line.strip():
                cnt, key = line.rstrip("\n").split("\t", 1)
                res[key] = int(cnt)
    return res


def main(argv: list[str]) -> int:
    if len(argv) < 3 or argv[1] not in ("extract", "compare"):
        print(__doc__, file=sys.stderr)
        return 2
    if argv[1] == "extract":
        cur = extract(argv[2:])
        for key in sorted(cur):
            print(f"{cur[key]}\t{key}")
        return 0
    base = read_baseline(argv[2])
    cur = extract(argv[3:])

    def strict(k: str) -> bool:
        return bool(ZERO_TOLERANCE) and k.startswith(ZERO_TOLERANCE)

    new = {
        k: (n if strict(k) else n - base[k])
        for k, n in cur.items()
        if strict(k) or n > base[k]
    }
    gone = sum(n - cur[k] for k, n in base.items() if n > cur[k])
    for key in sorted(new):
        print(f"new ({new[key]}): {key}")
    print(
        f"{sum(cur.values())} findings, {sum(new.values())} new, "
        f"{gone} in the baseline not seen (gone, or in files this run "
        "didn't compile)"
    )
    return 1 if new else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
