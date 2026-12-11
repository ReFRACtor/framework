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
    multiview                a build variant (env/Makefile VARIANT=multiview,
                             VLIDORT with 5 views), no L2_FP_* variable set
    oss                      a build variant (env/Makefile VARIANT=oss, the
                             AER OSS classes built), no L2_FP_* variable set

Each log starts with the line "L2_FP_STATE LONG=.. REALLY_LONG=.. TIMING=.."
that test/run_suite.sh wrote, which of the three variables the suite ran with.
The script refuses a log whose state is not the configuration's (a partial
run with another setting mixed into test/log, or a log from before this line
existed). Variables set together (say L2_FP_LONG_CHECK and L2_FP_TIMING_CHECK)
make the configuration "L2_FP_LONG_CHECK+L2_FP_TIMING_CHECK" (the names in the
order of the list above joined with "+"), accepted only if its expected file
test/unit/expected_skips/<that name>.txt exists (write it with --write). A
variant and variables are named the same way ("multiview+L2_FP_TIMING_CHECK").

The expected files assume the default RT dimensions (VLIDORT 1 view) except
multiview*, which are built with 5. A line starting with "? " is a case that
may skip or not: one whose skip depends on the data, not the configuration
(the full ABSCO tables, /data2/smythdata/Absco here, against the reduced
tables of test/unit/data/in/absco that other machines use). --write keeps
those lines.

  test_suites.py skips [--build DIR] [--config NAME]
      Exit 1 if the skips differ from the expected file (each difference
      listed) or a suite of the test list has no log (not run).

  test_suites.py skips --write [--build DIR] [--config NAME]
      Write the expected file from the run.

--config names the configuration (default: the one the L2_FP_* variables of
the environment give, after --variant NAME if given; a variant is never
inferred, so give --config multiview or --variant multiview when the build is
one. The skip_check.sh run by the unit_test and all_test targets passes
--variant from the CMake setting REFRACTOR_TEST_VARIANT). --build is the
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

VARS = ("L2_FP_LONG_CHECK", "L2_FP_REALLY_LONG_CHECK", "L2_FP_TIMING_CHECK")
VARIANTS = ("multiview", "oss")
STATE_RE = re.compile(r"^L2_FP_STATE LONG=(\w+) REALLY_LONG=(\w+) TIMING=(\w+)\s*$")
SKIP_RE = re.compile(r"SKIPPED: (\S+): (.*)$")
SRC = pathlib.Path(__file__).resolve().parent.parent

HEADER = """\
# C++ test cases expected to skip (REFRACTOR_SKIP_UNLESS) in a full ctest run of
# the unit tests, configuration "{config}", one "<suite>/<case>: <reason>" per line.
# Written by script/test_suites.py skips --write; compared by script/test_suites.py skips.
"""


def default_config(variant: str | None = None) -> str:
    """The configuration the L2_FP_* variables of the environment give, after
    the build variant if there is one."""
    on = [v for v in VARS if os.environ.get(v) is not None]
    parts = ([variant] if variant else []) + on
    return "+".join(parts) if parts else "default"


def config_vars(config: str) -> set[str]:
    """The L2_FP_* variables a configuration name sets (and check its parts)."""
    parts = config.split("+")
    if parts == ["default"]:
        return set()
    bad = [p for p in parts if p not in VARS and p not in VARIANTS]
    if bad:
        raise SystemExit(f"unknown configuration {config!r}: {bad} is none of {VARS + VARIANTS}")
    return {p for p in parts if p in VARS}


def log_state(log: pathlib.Path) -> set[str] | None:
    """The L2_FP_* variables a suite ran with, from the first line of its log."""
    with open(log, errors="replace") as f:
        m = STATE_RE.match(f.readline())
    if not m:
        return None
    return {v for v, x in zip(VARS, m.groups()) if x == "set"}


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


def collect(
    tdir: pathlib.Path, names: list[str], want_state: set[str]
) -> tuple[list[str], list[str], list[str]]:
    """The skip lines of the suites' logs, the suites without a log, and the
    suites whose log came from another configuration."""
    skips: list[str] = []
    missing: list[str] = []
    wrong: list[str] = []
    for s in names:
        log = tdir / "log" / f"{s}.log"
        if not log.exists():
            missing.append(s)
            continue
        state = log_state(log)
        if state != want_state:
            wrong.append(f"{s} ({'no L2_FP_STATE line' if state is None else 'ran with ' + (' '.join(sorted(state)) or 'none')})")
            continue
        for line in log.read_text(errors="replace").splitlines():
            m = SKIP_RE.search(line)
            if m:
                skips.append(f"{m.group(1)}: {m.group(2)}")
    return sorted(set(skips)), missing, wrong


def read_expected(fname: pathlib.Path) -> tuple[list[str], list[str]]:
    """The cases that must skip, and those that may ("? " lines)."""
    if not fname.exists():
        raise SystemExit(f"{fname} doesn't exist (write it with --write)")
    lines = [ln.rstrip("\n") for ln in fname.read_text().splitlines()
             if ln.strip() and not ln.startswith("#")]
    return (sorted(ln for ln in lines if not ln.startswith("? ")),
            sorted(ln[2:] for ln in lines if ln.startswith("? ")))


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("action", choices=["skips"])
    parser.add_argument("--build", help="the build directory")
    parser.add_argument("--config", default=None, help="configuration name (see above)")
    parser.add_argument("--variant", choices=VARIANTS, help="the build variant, in the configuration name")
    parser.add_argument("--write", action="store_true", help="write the expected file")
    parser.add_argument("--ctest", default="ctest")
    parser.add_argument(
        "--expected-dir", type=pathlib.Path, default=SRC / "test" / "unit" / "expected_skips"
    )
    args = parser.parse_args()
    config = args.config or default_config(args.variant)
    want_state = config_vars(config)
    fname = args.expected_dir / f"{config}.txt"
    if not args.write and len(want_state) > 1 and not fname.exists():
        print(f"{' and '.join(sorted(want_state))} are set together and {fname} doesn't exist: "
              "run one at a time, or write that file with --write")
        return 1
    tdir = test_dir(args.build)
    names = suites(tdir, args.ctest)
    got, missing, wrong = collect(tdir, names, want_state)
    if wrong:
        print(f"{len(wrong)} logs in {tdir / 'log'} are not from the configuration {config} "
              f"(L2_FP_* set: {' '.join(sorted(want_state)) or 'none'}): " + "; ".join(wrong[:5])
              + (f"; and {len(wrong) - 5} more" if len(wrong) > 5 else ""))
        return 1
    if missing:
        print(f"{len(missing)} suites of the test list have no log in {tdir / 'log'} (not run?): "
              + " ".join(missing))
        return 1
    if args.write:
        optional = read_expected(fname)[1] if fname.exists() else []
        fname.parent.mkdir(parents=True, exist_ok=True)
        fname.write_text(HEADER.format(config=config)
                         + "".join(f"{s}\n" for s in got if s not in optional)
                         + "".join(f"? {s}\n" for s in optional))
        print(f"Wrote {fname}: {len(got)} skipped test cases in {len(names)} suites")
        return 0
    want, optional = read_expected(fname)
    extra = sorted(set(got) - set(want) - set(optional))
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
