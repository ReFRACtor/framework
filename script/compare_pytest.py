#!/usr/bin/env python
"""Compare a pytest junit file with a baseline, test by test.

    compare_pytest.py [--expected FILE] [-v] BASELINE.xml NEW.xml ...

Each test (CLASSNAME::NAME from the junit files) gets an outcome: passed,
failed, error, skipped, xfailed, or missing (in one file and not the
other). Every test whose outcome changed is checked against the expected
differences file. A change it doesn't list is unexpected, and it is bad if
the test now fails, errors or is missing, or if a test that passed is now
skipped or xfailed (a test that stops running is the check that didn't
check). A change for the better (skipped to passed, a new test that
passes) is reported, not counted as bad.

Exits 1 if there are bad changes, 0 otherwise. It also prints how many of
the baseline's passes pass now: the progress measure for the change of
binding generator (plan F4 and F5, whose target is per test results, not
counts), with a junit file of the SWIG package as the baseline.
script/check_all.sh writes the python tests' junit file as
check_all_pytest.xml in each build directory (pytest's --junitxml, through
PYTEST_ADDOPTS); the C++ suites write test/junit/<suite>.xml
(test/run_suite.sh), which script/merge_boost_junit.py merges into one.

The expected differences file has one entry per line:

    PATTERN | OUTCOMES | REASON

PATTERN is a pattern for the test id (CLASSNAME::NAME, e.g.
"unit.binding_smoke_test::test_*[vector_*]"): "*" and "?" are wildcards, and
brackets are themselves (test ids have them for parameters). OUTCOMES is a comma separated
list of the outcomes the test may have now, or "any". REASON is required:
why the change is intended. "#" starts a comment line. The first entry
that matches a test is used. Entries that match no changed test are
listed at the end, so the file doesn't keep entries that no longer apply
(--strict makes them an error).

Reads pytest's junit, Boost.Test's (--logger=JUNIT) and ctest's
(--output-junit, which marks the outcome with a status attribute). Copied
from geocal (script/compare_pytest.py) for framework's FT0 on 2026-12-06.

A leading "tests." on the class name is dropped, so runs from python/ and
from python/tests compare. Several NEW files (e.g. one per environment)
are merged; a test in more than one keeps the worst outcome.
"""

from __future__ import annotations

import argparse
import collections
import dataclasses
import re
import sys
import xml.etree.ElementTree as ET

OUTCOMES = ("passed", "failed", "error", "skipped", "xfailed", "missing")
# Worst first, for merging several files.
SEVERITY = {
    "error": 0,
    "failed": 1,
    "missing": 2,
    "xfailed": 3,
    "skipped": 4,
    "passed": 5,
}


@dataclasses.dataclass
class Expected:
    pattern: str
    outcomes: frozenset[str] | None  # None for "any"
    reason: str
    line: int
    used: int = 0


def test_id(classname: str, name: str) -> str:
    classname = classname.removeprefix("tests.")
    return f"{classname}::{name}"


def outcome(tc: ET.Element) -> tuple[str, str]:
    """The outcome of a testcase element, and its message."""
    for tag in ("error", "failure"):
        e = tc.find(tag)
        if e is not None:
            return ("error" if tag == "error" else "failed", e.get("message") or "")
    e = tc.find("skipped")
    if e is not None:
        kind = "xfailed" if e.get("type") == "pytest.xfail" else "skipped"
        return (kind, e.get("message") or "")
    # ctest's --output-junit marks the outcome with a status attribute
    # ("run", "fail", "notrun", "disabled") and no child element for "fail".
    status = tc.get("status")
    if status == "fail":
        return ("failed", "")
    if status in ("notrun", "disabled"):
        return ("skipped", status)
    return ("passed", "")


def read_junit(fnames: list[str]) -> dict[str, tuple[str, str]]:
    res: dict[str, tuple[str, str]] = {}
    for fname in fnames:
        root = ET.parse(fname).getroot()
        for tc in root.iter("testcase"):
            tid = test_id(tc.get("classname") or "", tc.get("name") or "")
            r = outcome(tc)
            # pytest writes a teardown error as a second testcase with the
            # same id: keep the worst.
            if tid not in res or SEVERITY[r[0]] < SEVERITY[res[tid][0]]:
                res[tid] = r
    return res


def matches(tid: str, pattern: str) -> bool:
    """True if tid matches pattern, where only * and ? are special."""
    rx = re.escape(pattern).replace(r"\*", ".*").replace(r"\?", ".")
    return re.fullmatch(rx, tid) is not None


def read_expected(fname: str) -> list[Expected]:
    res = []
    with open(fname) as fh:
        for i, ln in enumerate(fh, 1):
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            parts = [p.strip() for p in s.split("|", 2)]
            if len(parts) != 3 or not parts[0] or not parts[2]:
                raise SystemExit(
                    f"{fname}:{i}: need 'PATTERN | OUTCOMES | REASON', got: {s}"
                )
            if parts[1] == "any":
                outs = None
            else:
                outs = frozenset(o.strip() for o in parts[1].split(","))
                bad = outs - set(OUTCOMES)
                if bad:
                    raise SystemExit(
                        f"{fname}:{i}: unknown outcome {', '.join(sorted(bad))}"
                    )
            res.append(Expected(parts[0], outs, parts[2], i))
    return res


def is_bad(old: str, new: str) -> bool:
    if new in ("failed", "error", "missing"):
        return True
    return old == "passed" and new != "passed"


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("baseline", help="the baseline junit file")
    p.add_argument("new", nargs="+", help="junit files of the run to check")
    p.add_argument("--expected", help="the expected differences file")
    p.add_argument(
        "--strict", action="store_true", help="unused expected entries are an error"
    )
    p.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="list the expected changes, not just count them",
    )
    args = p.parse_args(argv)

    base = read_junit([args.baseline])
    new = read_junit(args.new)
    expected = read_expected(args.expected) if args.expected else []

    bad: list[str] = []
    better: list[str] = []
    other: list[str] = []
    matched: dict[int, list[str]] = collections.defaultdict(list)
    for tid in sorted(base.keys() | new.keys()):
        old_o, _ = base.get(tid, ("missing", ""))
        new_o, msg = new.get(tid, ("missing", ""))
        if old_o == new_o:
            continue
        line = f"{tid}: {old_o} -> {new_o}" + (
            f" ({msg.splitlines()[0][:100]})" if msg else ""
        )
        e = next((e for e in expected if matches(tid, e.pattern)), None)
        if e is not None and (e.outcomes is None or new_o in e.outcomes):
            e.used += 1
            matched[e.line].append(line)
            continue
        if e is not None:
            line += f" [expected entry line {e.line} allows {', '.join(sorted(e.outcomes or ()))}]"
        if is_bad(old_o, new_o):
            bad.append(line)
        elif new_o == "passed":
            better.append(line)
        else:
            other.append(line)

    base_pass = [t for t, (o, _) in base.items() if o == "passed"]
    still = sum(1 for t in base_pass if new.get(t, ("missing", ""))[0] == "passed")
    count = collections.Counter(o for o, _ in new.values())
    print(f"Baseline passes that pass now: {still} of {len(base_pass)}")
    print("Now: " + ", ".join(f"{count[o]} {o}" for o in OUTCOMES if count[o]))

    for title, lst in (
        ("Unexpected, bad", bad),
        ("Unexpected, other", other),
        ("Unexpected, now passing", better),
    ):
        if lst:
            print(f"\n{title} ({len(lst)}):")
            for ln in lst:
                print("  " + ln)
    nexp = sum(e.used for e in expected)
    if nexp:
        print(f"\nExpected changes: {nexp}")
        for e in expected:
            if e.used:
                print(f"  {e.used:5d}  {e.pattern}: {e.reason}")
                if args.verbose:
                    for ln in matched[e.line]:
                        print("           " + ln)
    unused = [e for e in expected if not e.used]
    if unused:
        print(f"\nExpected entries that match no change ({len(unused)}):")
        for e in unused:
            print(f"  line {e.line}: {e.pattern}")
    return 1 if bad or (args.strict and unused) else 0


if __name__ == "__main__":
    sys.exit(main())
