# Run a snippet in a fresh interpreter, for cases that end the process
# (a segmentation fault, an abort, a Fortran STOP): a crash can't be held by
# an in-process xfail.
#
# How a crash shows depends on the build, so the tests don't name one signal:
# a null shared_ptr is boost's assertion (SIGABRT) with C asserts on and a
# SIGSEGV without; an index outside a std::vector is libstdc++'s assertion
# (SIGABRT) at -O0, where gcc 15 and later turn _GLIBCXX_ASSERTIONS on, and a
# SIGSEGV or nothing at all otherwise; under the address or undefined
# sanitizer the sanitizer reports it and exits with status 1. A crash that
# comes from a Blitz++ range check (BZ_DEBUG, Debug builds without the
# undefined sanitizer) or from a C assert (no NDEBUG) is an access outside an
# array in a build without those checks: undefined behaviour, which may crash,
# return garbage or write over other memory. Those tests skip in such a build
# (skip_unless_blitz_checks, skip_unless_c_asserts) instead of asserting one
# outcome of undefined behaviour.
import functools
import mmap
import os
import subprocess
import sys
import textwrap

import pytest

PREAMBLE = "import numpy as np\nimport refractor.framework as rf\n"

# Long enough for a -O0 coverage or sanitizer build under a parallel test
# run: reading lambertian_example_config.bin.gz alone takes over 30 s at -O0,
# and the 120 s this was timed out there.
DEFAULT_TIMEOUT = 900


def run_python(code, timeout=DEFAULT_TIMEOUT):
    """Run code (the refractor.framework and numpy imports are prepended)
    in a subprocess and return the CompletedProcess. The environment is the
    test's (pytest_wrap.sh set it), so the installed package is the one run."""
    return subprocess.run([sys.executable, "-c", PREAMBLE + textwrap.dedent(code)],
                          capture_output=True, text=True, timeout=timeout)


SANITIZER_REPORTS = ("ERROR: AddressSanitizer", "runtime error:")


def crashed(r):
    """True if the process r (a CompletedProcess) crashed: it was killed by a
    signal, whichever, or a sanitizer reported an error and ended it."""
    if r.returncode < 0:
        return True
    return r.returncode != 0 and any(s in r.stderr for s in SANITIZER_REPORTS)


def assert_crashed(r, message=None):
    """Assert the process r crashed (see crashed), and if message is given
    that its stderr contains it."""
    assert crashed(r), (f"expected a crash, the process ended with status {r.returncode}:\n"
                        f"{r.stdout[-1000:]}\n{r.stderr[-2000:]}")
    if message is not None:
        assert message in r.stderr, r.stderr[-2000:]


def _swig_wrap_path():
    import refractor.framework_swig as fs
    d = os.path.dirname(fs.__file__)
    for f in sorted(os.listdir(d)):
        if f.startswith("_swig_wrap") and f.endswith(".so"):
            return os.path.join(d, f)
    raise RuntimeError(f"No _swig_wrap*.so in {d}")


@functools.lru_cache(maxsize=None)
def _swig_wrap_contains(marker):
    with open(_swig_wrap_path(), "rb") as f:
        with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as m:
            return m.find(marker) >= 0


def have_blitz_checks():
    """True if the installed SWIG wrapper was built with Blitz++'s range
    checks (BZ_DEBUG). Their message text is compiled in only then; reading it
    from the library doesn't depend on any bug still being there, as a probe
    that indexes out of range would."""
    return _swig_wrap_contains(b"Possible range for index")


def have_c_asserts():
    """True if the installed SWIG wrapper calls assert() (built without
    NDEBUG): it imports __assert_fail only then."""
    return _swig_wrap_contains(b"__assert_fail")


def skip_unless_blitz_checks(what):
    """Skip a test whose crash is a Blitz++ range check: without the checks
    the access outside the array is undefined behaviour (what describes it)."""
    if not have_blitz_checks():
        pytest.skip(f"build without Blitz++ range checks (BZ_DEBUG): {what} is "
                    "undefined behaviour there, not a reliable crash")


def skip_unless_c_asserts(what):
    """Skip a test whose crash is a C assert, in a build with NDEBUG."""
    if not have_c_asserts():
        pytest.skip(f"build with NDEBUG (C asserts off): {what}")


def running_under_asan():
    """True when the interpreter runs with AddressSanitizer preloaded (a
    build with -DREFRACTOR_SANITIZERS; pytest_wrap.sh sets LD_PRELOAD)."""
    return "asan" in os.environ.get("LD_PRELOAD", "")


def skip_under_asan(what):
    """Skip a crash test whose crash ASan prevents: freed memory stays in
    ASan's quarantine, so a read of it through code ASan didn't instrument
    (numpy, the interpreter) neither crashes nor is reported."""
    if running_under_asan():
        pytest.skip(f"under AddressSanitizer: {what} reads freed memory "
                    "through uninstrumented code, which ASan doesn't see")

