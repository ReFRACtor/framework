#! /usr/bin/env python
"""List, commit by commit, where a test's expectation changed.

Usage: expected_changes.py [BASE] > report.txt
BASE defaults to the commit that added the modernization plan. (From
cxx-python-skeleton's kit, which compares two trees; here each commit is
looked at alone, since its message is where the reason should be, and a
formatting commit would hide the rest.)

For every commit that isn't a merge, the hunks of the C++ and python tests
where a checking line (BOOST_CHECK..., assert, approx, pytest.raises, ...)
changed in a way that is not just syntax:

  NUMBER     a hunk with a checking line whose removed lines don't hold the
             same numbers as its added lines (an expected value or a
             tolerance changed)
  REMOVED    checking lines were removed and fewer were added
  STRING     the text a check looks for changed
  MARK       an xfail, skip or expected failure was added or removed

and the files of expected values (test/unit/data, python/tests, the skip
lists) that were modified, not those added or deleted. A moved file is
followed. Each is to be read: is there a recorded reason for the change?
"""

from __future__ import annotations

import collections
import os
import re
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BASE = sys.argv[1] if len(sys.argv) > 1 else "07366339"
CHECK = re.compile(
    r"BOOST_(CHECK|REQUIRE|TEST|FAIL)|\bassert\b|approx\(|assert_almost|assert_allclose|pytest\.raises|npt\."
)
MARK = re.compile(
    r"xfail|pytest\.mark\.skip|pytest\.skip|expected_failures|disabled\(\)"
)
STR = re.compile(r'"(?:[^"\\]|\\.)*"')
NUM = re.compile(r"(?<![\w.])-?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?(?![\w.])")


def numbers(lines: list[str]) -> list[float]:
    res = []
    for ln in lines:
        res += [float(x) for x in NUM.findall(ln)]
    return res


PATHS = ["lib", "python", "test/unit"]


def git(*a: str) -> str:
    return subprocess.run(["git", "-C", REPO, *a], capture_output=True, check=True).stdout.decode(errors="replace")


def hunks_of(commit: str) -> list[tuple[str, str, list[str], list[str]]]:
    res: list[tuple[str, str, list[str], list[str]]] = []
    fname = ""
    for ln in git("show", "--format=", "-U0", "-M", "-w", commit, "--", "lib", "python").splitlines():
        if ln.startswith("+++ "):
            fname = ln[6:]
        elif ln.startswith("@@"):
            res.append((fname, ln.split("@@")[1].strip(), [], []))
        elif ln.startswith("-") and not ln.startswith("--- ") and res:
            res[-1][2].append(ln[1:])
        elif ln.startswith("+") and res:
            res[-1][3].append(ln[1:])
    return res


def kinds_of(minus: list[str], plus: list[str]) -> list[str]:
    mc = [x for x in minus if CHECK.search(x)]
    pc = [x for x in plus if CHECK.search(x)]
    kinds = []
    if any(MARK.search(x) for x in minus) or (minus and any(MARK.search(x) for x in plus)):
        kinds.append("MARK")
    if mc and len(pc) < len(mc):
        kinds.append("REMOVED")
    if (mc or pc) and minus and plus and sorted(numbers(minus)) != sorted(numbers(plus)):
        kinds.append("NUMBER")
    ms = sorted(q for x in mc for q in STR.findall(x))
    ps = sorted(q for x in pc for q in STR.findall(x))
    if mc and pc and ms != ps:
        kinds.append("STRING")
    return kinds


def main() -> None:
    counts: collections.Counter = collections.Counter()
    ncommit = 0
    for c in git("log", "--format=%H", "--no-merges", "--reverse", "--first-parent", f"{BASE}..HEAD", "--", *PATHS).split():
        out = []
        for f, where, minus, plus in hunks_of(c):
            if not re.search(r"_test\.(cc|py)$|/tests/|fixture", f):
                continue
            kinds = kinds_of(minus, plus)
            if not kinds:
                continue
            counts.update(kinds)
            out.append("\n".join([f"  {f} @@ {where}  [{' '.join(kinds)}]",
                                  *("    - " + x.strip()[:170] for x in minus[:12]),
                                  *("    + " + x.strip()[:170] for x in plus[:12])]))
        data = [ln for ln in git("show", "--format=", "--name-status", "-M", c, "--", "test/unit", "python/tests").splitlines()
                if re.match(r"M|R0|R[1-9]\d\b", ln) and not re.search(r"\.(cc|h|py|cmake)$|CMakeLists", ln)]
        counts["DATA"] += len(data)
        if out or data:
            ncommit += 1
            print("=" * 78 + "\n" + git("log", "-1", "--format=%h %ad%n%B", "--date=short", c).strip())
            print("-" * 30)
            if data:
                print(f"  {len(data)} files of expected values modified:", *(d.split("\t")[-1] for d in data[:25]), *(["..."] if len(data) > 25 else []), sep="\n    ")
            print("\n".join(out))
    print("=" * 78 + f"\n{ncommit} commits since {BASE}:", dict(counts))


if __name__ == "__main__":
    main()
