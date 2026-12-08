# Run a snippet in a fresh interpreter, for cases that end the process
# (a segmentation fault, an abort, a Fortran STOP): a crash can't be held by
# an in-process xfail.
import subprocess
import sys
import textwrap

PREAMBLE = "import numpy as np\nimport refractor.framework as rf\n"


def run_python(code, timeout=120):
    """Run code (the refractor.framework and numpy imports are prepended)
    in a subprocess and return the CompletedProcess. The environment is the
    test's (pytest_wrap.sh set it), so the installed package is the one run."""
    return subprocess.run([sys.executable, "-c", PREAMBLE + textwrap.dedent(code)],
                          capture_output=True, text=True, timeout=timeout)
