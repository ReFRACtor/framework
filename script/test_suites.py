#!/usr/bin/env python3
"""Compare the C++ test cases skipped in a ctest run with the expected list.

A test case skipped with REFRACTOR_SKIP_UNLESS (lib/Support/unit_test_support.h)
prints "SKIPPED: <suite>/<case>: <reason>"; test/run_suite.sh keeps each
suite's output in <build>/test/log/<suite>.log. This collects those lines
from the suites of the test list (ctest -N, so the log of a suite that no
longer exists isn't counted) and compares them with the committed
expected-skips file of the configuration, test/unit/expected_skips/<config>.txt:

    default                  no L2_FP_* variable set
    L2_FP_LONG_CHECK         the long tests run
    L2_FP_REALLY_LONG_CHECK  the long and really long tests run
    L2_FP_TIMING_CHECK       the timing tests run

  test_suites.py skips [--build DIR] [--config NAME]
      Exit 1 if the skips differ from the expected file (each difference
      listed) or a suite of the test list has no log (not run).

  test_suites.py skips --write [--build DIR] [--config NAME]
      Write the expected file from the run.

--config defaults to the configuration the L2_FP_* variables of the
environment give (really long before long before timing). --build is the
build directory (default: the current directory's build, found from
CTestTestfile.cmake in . or test/). Adapted from geocal's script/test_suites.py
for framework's FT0 (2026-12-06).
"""

from __future__ import annotations

import argparse
import os
import pathlib
import re
import subprocess
import sys

CONFIGS = ("default", "L2_FP_LONG_CHECK", "L2_FP_REALLY_LONG_CHECK", "L2_FP_TIMING_CHECK")
SKIP_RE = re.compile(r"SKIPPED: (\S+): (.*)$")
SRC = pathlib.Path(__file__).resolve().parent.parent

HEADER = """\
# C++ test cases expected to skip (REFRACTOR_SKIP_UNLESS) in a full ctest run of
# the unit tests, configuration "{config}", one "<suite>/<case>: <reason>" per line.
# Written by script/test_suites.py skips --write; compared by script/test_suites.py skips.
"""


def default_config() -> str:
    for c in ("L2_FP_REALLY_LONG_CHECK", "L2_FP_LONG_CHECK", "L2_FP_TIMING_CHECK"):
        if os.environ.get(c):
            return c
    return "default"


def test_dir(build: str | None) -> pathlib.Path:
    for d in ([pathlib.Path(build) / "test"] if build else [pathlib.Path("."), pathlib.Path("test")]):
        if (d / "CTestTestfile.cmake").exists() and (d / "run_suite.sh").exists():
            return d.resolve()
    raise SystemExit("can't find the build directory's test/ (give --build)")


def suites(tdir: pathlib.Path, ctest: str) -> list[str]:
    """The unit/<suite> tests of the test list."""
    r = subprocess.run(
        [ctest, "-N", "-R", "^unit/"], cwd=tdir, capture_output=True, text=True, check=True
    )
    res = re.findall(r"Test +#\d+: unit/(\S+)", r.stdout)
    if not res:
        raise SystemExit(f"ctest -N in {tdir} lists no unit/ tests:\n{r.stdout}{r.stderr}")
    return res


def collect(tdir: pathlib.Path, names: list[str]) -> tuple[list[str], list[str]]:
    """The skip lines of the suites' logs, and the suites without a log."""
    skips: list[str] = []
    missing: list[str] = []
    for s in names:
        log = tdir / "log" / f"{s}.log"
        if not log.exists():
            missing.append(s)
            continue
        for line in log.read_text(errors="replace").splitlines():
            m = SKIP_RE.search(line)
            if m:
                skips.append(f"{m.group(1)}: {m.group(2)}")
    return sorted(set(skips)), missing


def read_expected(fname: pathlib.Path) -> list[str]:
    if not fname.exists():
        raise SystemExit(f"{fname} doesn't exist (write it with --write)")
    return sorted(
        ln.rstrip("\n")
        for ln in fname.read_text().splitlines()
        if ln.strip() and not ln.startswith("#")
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("action", choices=["skips"])
    parser.add_argument("--build", help="the build directory")
    parser.add_argument("--config", choices=CONFIGS, default=None)
    parser.add_argument("--write", action="store_true", help="write the expected file")
    parser.add_argument("--ctest", default="ctest")
    parser.add_argument(
        "--expected-dir", type=pathlib.Path, default=SRC / "test" / "unit" / "expected_skips"
    )
    args = parser.parse_args()
    config = args.config or default_config()
    tdir = test_dir(args.build)
    names = suites(tdir, args.ctest)
    got, missing = collect(tdir, names)
    if missing:
        print(f"{len(missing)} suites of the test list have no log in {tdir / 'log'} (not run?): "
              + " ".join(missing))
        return 1
    fname = args.expected_dir / f"{config}.txt"
    if args.write:
        fname.parent.mkdir(parents=True, exist_ok=True)
        fname.write_text(HEADER.format(config=config) + "".join(f"{s}\n" for s in got))
        print(f"Wrote {fname}: {len(got)} skipped test cases in {len(names)} suites")
        return 0
    want = read_expected(fname)
    extra = sorted(set(got) - set(want))
    gone = sorted(set(want) - set(got))
    for s in extra:
        print(f"skipped, not expected: {s}")
    for s in gone:
        print(f"expected to skip, didn't: {s}")
    if extra or gone:
        print(f"{len(extra) + len(gone)} differences from {fname}")
        return 1
    print(f"{len(got)} skipped test cases in {len(names)} suites, as {fname} expects")
    return 0


if __name__ == "__main__":
    sys.exit(main())
