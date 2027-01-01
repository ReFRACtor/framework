#! /usr/bin/env python
"""Compile the library again with warning flags the build doesn't use, and list the warnings.

Usage: run_probe.sh extra_warnings.py [FLAG ...] > report.txt
(from cxx-python-skeleton's kit)

Takes each compile command from $BH_BUILD/compile_commands.json, adds the
flags, sends the object to /dev/null, and runs it; nothing is written in the
build directory. Test files, the SWIG wrapper and thirdparty are left out.
The default flags are those beyond the build's own (REFRACTOR_WARNINGS in
CMakeLists.txt). BH_ONLY: a regular expression of the files. BH_JOBS:
processes (default 6). Prints each distinct warning once, by flag, then the
counts.
"""

from __future__ import annotations

import collections
import concurrent.futures
import json
import os
import re
import shlex
import subprocess
import sys

FLAGS = sys.argv[1:] or [
    "-Wfloat-equal",
    "-Wnull-dereference",
    "-Wuseless-cast",
    "-Wcast-align=strict",
    "-Wdouble-promotion",
    "-Warith-conversion",
    "-Wstrict-overflow=2",
    "-Walloc-zero",
    "-Wformat-overflow=2",
    "-Wformat-truncation=2",
    "-Wstringop-overflow=4",
    "-Warray-bounds=2",
    "-Wredundant-decls",
    "-Wunused-macros",
    "-Wextra-semi",
    "-Wzero-as-null-pointer-constant",
    "-Wmismatched-tags",
    "-Wredundant-tags",
    "-Wunsafe-loop-optimizations",
    "-Wtrampolines",
    "-Wvla",
]
BUILD = os.environ["BH_BUILD"]
REPO = os.environ["BH_REPO"]
WARN = re.compile(r"^(\S+?):(\d+):\d+: warning: (.*) \[(-W[^\]]+)\]$")


def one(entry: dict) -> list[tuple[str, str, str, str]]:
    args = (
        shlex.split(entry["command"])
        if "command" in entry
        else list(entry["arguments"])
    )
    out = []
    skip = False
    for a in args:
        if skip:
            skip = False
            continue
        if a == "-o":
            skip = True
            continue
        if a.startswith(("-MD", "-MP", "-MT", "-MF", "-Werror")):
            skip = a in ("-MT", "-MF")
            continue
        # The compile database is written for clang's tools.
        if (
            a.startswith("--gcc-install-dir")
            or a.endswith("clangd_shim")
            or a == "-std=gnu++11"
        ):
            continue
        out.append(a)
    cmd = [*out, *FLAGS, "-o", "/dev/null"]
    p = subprocess.run(
        cmd, cwd=entry["directory"], capture_output=True, text=True, check=False
    )
    # A directory, to keep each file's whole compiler output
    raw = os.environ.get("BH_RAW")
    if raw and p.stderr:
        with open(
            os.path.join(raw, os.path.basename(entry["file"]) + ".txt"), "w"
        ) as fh:
            fh.write(p.stderr)
    res = []
    if p.returncode != 0:
        err = next(
            (ln for ln in p.stderr.splitlines() if "error" in ln), p.stderr[-200:]
        )
        res.append(
            ("COMPILE FAILED", os.path.relpath(entry["file"], REPO), "0", err[:200])
        )
    for ln in p.stderr.splitlines():
        m = WARN.match(ln)
        if m:
            f = os.path.normpath(os.path.join(entry["directory"], m.group(1)))
            if f.startswith(REPO):
                res.append(
                    (m.group(4), os.path.relpath(f, REPO), m.group(2), m.group(3))
                )
    return res


def main() -> None:
    with open(os.path.join(BUILD, "compile_commands.json")) as fh:
        entries = [
            e
            for e in json.load(fh)
            if "/lib/" in e["file"]
            and e["file"].startswith(os.path.realpath(REPO))
            and e["file"].endswith(".cc")
            and not re.search(r"_test\.cc|fixture|unit_test", e["file"])
        ]
    # A regular expression on the file name, to try flags on a few files
    only = os.environ.get("BH_ONLY")
    if only:
        entries = [e for e in entries if re.search(only, e["file"])]
    seen: set = set()
    with concurrent.futures.ThreadPoolExecutor(
        int(os.environ.get("BH_JOBS", "6"))
    ) as ex:
        for res in ex.map(one, entries):
            seen.update(res)
    by_flag = collections.defaultdict(list)
    for flag, f, line, msg in sorted(seen, key=lambda r: (r[0], r[1], int(r[2]))):
        by_flag[flag].append(f"{f}:{line}: {msg}")
    for flag, rows in sorted(by_flag.items()):
        print(f"\n== {flag}: {len(rows)}")
        for r in rows:
            print("  " + r)
    print(
        f"\n{len(entries)} files compiled; "
        + ", ".join(f"{k} {len(v)}" for k, v in sorted(by_flag.items()))
    )


if __name__ == "__main__":
    main()
