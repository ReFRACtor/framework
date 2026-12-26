# None for a pointer or reference argument. SWIG accepts None for every
# boost::shared_ptr or reference argument, and C++ dereferences it: the
# interpreter ends. A crash can't be held by an xfail, so each case runs in
# its own subprocess and asserts that it crashed: SIGABRT from boost's
# assertion on the null shared_ptr in a build with C asserts, SIGSEGV where
# nothing checks (a Release build gives SIGSEGV for every case), a sanitizer
# report in a sanitizer build. Changed 2026-12-08: the cases named the Debug
# build's signal; any crash is accepted now (crash_support.assert_crashed).
# Fixed by F5 step 5's None rule (DR32).

import pytest

import numpy as np
import os
import refractor.framework as rf

from test_support import *
from test_support.crash_support import run_python, assert_crashed

PS = "ps = rf.PressureSigma([0, 0], [0.5, 1.0], 1000.0)\n"

# (id, code)
CASES = [
    # the two cases the plan names
    ("absorber_vmr_level_pressure", "rf.AbsorberVmrLevel(None, np.array([1.0, 2.0]), 'O2')"),
    ("state_vector_add_observer", "rf.StateVector().add_observer(None)"),
    # more found by FT7
    ("state_vector_remove_observer", "rf.StateVector().remove_observer(None)"),
    ("pressure_add_observer", PS + "ps.add_observer(None)"),
    ("pressure_remove_observer", PS + "ps.remove_observer(None)"),
    ("absorber_vmr_level_mapping", PS + "rf.AbsorberVmrLevel(ps, np.array([1.0, 1.0]), 'O2', None)"),
    ("absorber_absco", "rf.AbsorberAbsco([], None, None, [], [], None)"),
    ("ils_grating", "rf.IlsGrating(None, None)"),
    ("lidort_rt_atmosphere", "rf.LidortRt(None, None, np.zeros(1), np.zeros(1), np.zeros(1), False, 8, 16, False)"),
    ("twostream_rt_atmosphere", "rf.TwostreamRt(None, None, np.zeros(1), np.zeros(1), np.zeros(1))"),
    # constructors that keep the None: the crash comes at first use
    ("nlls_solver_gsl_solve", "rf.NLLSSolverGSL(None, 100).solve()"),
    ("nlls_solver_lm_solve", "rf.NLLSSolverLM(None, 100).solve()"),
    ("nlls_max_likelihood_residual", "rf.NLLSMaxLikelihood(None).residual"),
    ("connor_cost_function_cost", "rf.ConnorCostFunction(None, None, None).cost_function(np.zeros(3))"),
    ("connor_solver_solve", "rf.ConnorSolver(None, None).solve(np.zeros(3), np.zeros(3), np.eye(3))"),
]


# Origin: plan FT7, bug 33: crash, one process per case
@pytest.mark.parametrize("code", [c[1] for c in CASES], ids=[c[0] for c in CASES])
def test_none_argument_crashes(code):
    r = run_python(code)
    assert_crashed(r)


# Origin: plan FT7, bug 33: Spectrum constructor, either argument
@pytest.mark.parametrize("args", ["None, None",
                                  "rf.SpectralDomain(np.arange(3.0), rf.Unit('nm')), None",
                                  "None, rf.SpectralRange(np.arange(3.0), rf.Unit('W'))"],
                         ids=["both", "range", "domain"])
def test_spectrum_none_crashes(args):
    r = run_python(f"rf.Spectrum({args})")
    assert_crashed(r)


# Origin: plan FT7, bug 33: ConnorSolver.solve(None, ...) of a solver from a
# configuration (None for the initial guess array)
@require_serialize
def test_connor_solver_solve_none_array_crashes():
    r = run_python(f"""
        import os
        os.environ.setdefault("abs_top_srcdir", {os.environ['abs_top_srcdir']!r})
        c = rf.read_shelve({serialized_test_data_dir + "lambertian_example_config.bin.gz"!r})
        x = np.zeros(20)
        solver = rf.ConnorSolver(rf.ConnorCostFunction(c.state_vector, c.forward_model, c.observation),
                                 rf.ConnorConvergence(c.forward_model, 2.0, 7, 2, 1.4), 10.0)
        solver.solve(None, x, np.eye(20))
        """)
    assert_crashed(r)


# Origin: plan FT7: the wrapper refuses None where it converts a value (a
# string, an array, an int), with a TypeError
@pytest.mark.parametrize("code", ["rf.Unit(None)", "rf.HdfFile(None)", "rf.ArrayWithUnit_double_1(None, 'm')",
                                  "rf.StateVector().update_state(None)", "rf.vector_int().append(None)"])
def test_none_for_a_value_is_a_type_error(code):
    with pytest.raises(TypeError):
        eval(code, {"rf": rf, "np": np})
