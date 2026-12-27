from test_support import *
import numpy as np
import pytest

def test_gsl_bard():
    '''Use GSL solver to find solution solve bard problem.'''
    nlls = rf.BardNLLSProblem()
    nlls.parameters = [1.0,1.0,1.0]
    solver =rf.NLLSSolverGSL(nlls, 100, 1e-5, 1e-5, 1e-5, False)
    assert nlls.cost >  0.01
    solver.solve()
    assert nlls.cost <  0.01
    # This illustrated a previous memory leak message from SWIG 
    # - this has been fixed now.
    pt = solver.accepted_points
    assert len(pt) > 3

def test_fm(sample_forward_model):
    '''This illustrates our previous lack of support of 
    boost::optional<blitz::Range> - fixed now'''
    assert sample_forward_model.stacked_pixel_range(0).first() == 0
    assert sample_forward_model.stacked_pixel_range(0).last() == 835

def test_to_list():
    '''This ensures there are no problems with ArrayAd::to_list'''
    a = rf.ArrayAd_double_1(2,3)
    a[0] = rf.AutoDerivativeDouble(1)
    a[1] = rf.AutoDerivativeDouble(2)
    # If a vector was used instead of a list then the following would
    # result in an error, because the vector gets freeded
    # while we still have the [0] in python - leading to a pointer to free
    # memory. Not a general problem, most of our vectors are native types
    # (e.g., double) or boost::shared_ptr which doesn't have the same issue.
    # A std::vector<AutoDerivative<double> > is a special case that causes
    # problems. Therefore, its best to create a list on the Python side
    # iteratively instead of letting SWIG convert a vector to a list.
    #
    # Run with "valgrind --log-file=temp.log --malloc-fill=0xff
    # --free-fill=0xff `which python` `which pytest`" to force freeded data
    # to NaN so we can fully illustrate this problem.
    # This passes now, but failed when a vector was used previously.
 
    assert a.to_list()[0].value == a[0].value

    # Even with a vector, this would succeeds, because the vector is still
    # around in "t" while the value is being used.
    t = a.to_list()
    assert t[0].value == a[0].value
    


# ---------------------------------------------------------------------------
# Failure paths (plan FT7). None for the problem (bug 33) is in
# none_argument_test.py.

def _bard(parameters=(1.0, 1.0, 1.0)):
    p = rf.BardNLLSProblem()
    if parameters is not None:
        p.parameters = list(parameters)
    return p


# Origin: plan FT7: parameters of the wrong size are refused naming the sizes
@pytest.mark.parametrize("params", [[1.0, 1.0], [1.0] * 4, []])
def test_problem_parameters_of_the_wrong_size(params):
    p = rf.BardNLLSProblem()
    with pytest.raises(RuntimeError, match="does not have the expected size"):
        p.parameters = params


# Origin: plan FT7: a problem solved before its parameters are set; a rank 2
# array for the parameters
def test_solve_without_parameters_and_with_a_matrix():
    with pytest.raises(RuntimeError, match="Expected size 3 Got size 0"):
        rf.NLLSSolverGSL(_bard(None), 100).solve()
    with pytest.raises(TypeError):
        _bard(None).parameters = np.zeros((3, 3))


# Origin: plan FT7: limits that make no sense are accepted without an error
# (a limit of zero or fewer evaluations, a negative tolerance) and the solver
# returns early, not converged (the converged cost is 0.0041)
@pytest.mark.parametrize("args", [(0,), (-5,), (100, -1e-5, -1e-5, -1.0)])
def test_gsl_solver_with_meaningless_limits_does_nothing(args):
    p = _bard()
    start = p.cost
    rf.NLLSSolverGSL(p, *args).solve()
    assert p.cost < start and p.cost > 0.1


# Origin: plan FT7: the same for the LM solver with 0 or fewer evaluations
@pytest.mark.parametrize("n", [0, -3])
def test_lm_solver_with_no_evaluations_does_nothing(n):
    p = _bard()
    start = p.cost
    rf.NLLSSolverLM(p, n).solve()
    assert p.cost < start and p.cost > 0.1


# Origin: plan FT7: NaN parameters: the cost is NaN and the GSL solver
# returns with the NaN (no error)
def test_nan_parameters_give_nan_cost_and_gsl_returns():
    p = _bard([np.nan] * 3)
    assert np.isnan(p.cost)
    rf.NLLSSolverGSL(p, 20).solve()
    assert np.isnan(p.cost)


# Origin: plan FT7, bug 101: NLLSSolverLM.solve() never returned when the
# parameters were NaN or infinite, whatever the limit on the cost function
# calls (1 here): a hang, so the case runs in a subprocess with a timeout,
# which starts once the subprocess has imported the package (the import is
# slow in a -O0 or sanitizer build). Changed F0 step 9 (fixed): a strict
# xfail before; the solver now stops with the status ERROR, as it does when
# the problem reports an error.
@pytest.mark.parametrize("bad", ["nan", "inf"])
def test_lm_solver_nan_parameters_terminates(bad):
    import subprocess
    import sys
    code = ("import numpy as np, refractor.framework as rf\n"
            "print('imported', flush=True)\n"
            f"p = rf.BardNLLSProblem(); p.parameters = [float('{bad}')] * 3\n"
            "s = rf.NLLSSolverLM(p, 1); s.solve()\n"
            "print(s.status_str, flush=True)\n")
    proc = subprocess.Popen([sys.executable, "-c", code], stdout=subprocess.PIPE, text=True)
    try:
        assert proc.stdout.readline().strip() == "imported"
        proc.wait(timeout=60)
        assert proc.returncode == 0
        assert proc.stdout.readline().strip() == "ERROR"
    finally:
        proc.kill()
        proc.wait()
        proc.stdout.close()
