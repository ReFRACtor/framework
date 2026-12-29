# The C++ messages go to Python's logging (python_logger.py). Each case is a
# process of its own: the C++ logger is one for the process.
# Origin: review pass 1 of 2026-12, decision 10 (DP9)
import subprocess
import sys

import pytest

# FdForwardModel::radiance writes two INFO messages for one state vector element
program = """
import numpy as np
import refractor.framework as rf

class ConstantForwardModel(rf.ForwardModel):
    def _v_num_channels(self):
        return 1

    def setup_grid(self):
        pass

    def spectral_domain(self, i):
        return rf.SpectralDomain(np.arange(3.0), rf.Unit("nm"))

    def radiance(self, i, skip_jacobian=False):
        return rf.Spectrum(self.spectral_domain(i), rf.SpectralRange(np.ones(3), rf.Unit("W")))

sv = rf.StateVector()
sv.update_state(np.ones(1))
fm = rf.FdForwardModel(ConstantForwardModel(), sv, np.zeros(1))
{setup}
fm.radiance(0)
"""
message = "Finite Difference FM: Unperturbed radiances"


def run(setup=""):
    r = subprocess.run([sys.executable, "-c", program.format(setup=setup)], check=False, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout, r.stderr


def test_info_is_not_shown_by_default():
    assert run() == ("", "")


@pytest.mark.parametrize("name", ["", "refractor", "refractor.framework"])
def test_info_with_logging_configured(name):
    out, err = run(f"""
import logging, sys
logging.basicConfig(stream=sys.stdout, format="%(name)s %(levelname)s: %(message)s")
logging.getLogger({name!r}).setLevel(logging.INFO)
""")
    assert err == ""
    assert out.splitlines()[0] == f"refractor.framework INFO: {message}"
    assert len(out.splitlines()) == 2


def test_warning_is_shown_on_stderr():
    # The logger the bridge writes to, with logging's own defaults
    out, err = run("""
import logging
log = rf.PythonFpLogger(logging.getLogger("refractor.framework"))
log.write(rf.LogImp.WARNING, "a warning\\n")
log.write(rf.LogImp.INFO, "not this\\n")
""")
    assert (out, err) == ("", "a warning\n")


def test_stdout_as_a_cpp_program():
    out, err = run("rf.FpLogger.turn_on_logger()")
    assert err == ""
    assert out.splitlines()[0].split(maxsplit=1) == ["INFO:", message]


def test_turned_off():
    assert run("import logging; logging.basicConfig(level=logging.INFO); rf.PythonFpLogger.turn_off_logger()") == ("", "")


# Origin: review pass 1 of 2026-12: each message leaked its text, the
# method's name and what the method returned
def test_messages_are_released():
    r = subprocess.run([sys.executable, "-c", """
import sys
import refractor.framework as rf

class Log:
    last = None
    def info(self, m):
        self.last = m

log = Log()
out = rf.PythonFpLogger(log)
out.write(rf.LogImp.INFO, "a message\\n")
print(sys.getrefcount(log.last))
"""], check=False, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    # The attribute and getrefcount's argument
    assert int(r.stdout) == 2
