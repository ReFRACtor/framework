import pytest

pytest.importorskip("netCDF4")

import numpy as np
import pytest
import refractor.framework as rf
from refractor.framework.factory import param
from refractor.framework.heritage import LegacyConnorSolver

from test_support import *
from test_support.creator_support import *
from factory_creator_retrieval_test import fresh, solver_cfg


# Origin: plan FT5 (A15)
def test_legacy_connor_solver(fresh):
    s = build(LegacyConnorSolver, max_iteration=2,
              max_divergence=1, max_chisq=1.4, threshold=2.0,
              gamma_initial=10.0, **solver_cfg(fresh))
    assert isinstance(s, rf.ConnorSolver)
    # solve takes no arguments or none of the three it needs (the wrapper
    # uses the creator's)
    with pytest.raises(Exception, match="Wrong number of arguments"):
        s.solve(a=1)
    with pytest.raises(param.ParamError):
        build(LegacyConnorSolver, max_iteration=2.5,
              max_divergence=1, max_chisq=1.4, threshold=2.0,
              gamma_initial=10.0, **solver_cfg(fresh))


def legacy_solver_with_recorded_solve(fresh):
    s = build(LegacyConnorSolver, max_iteration=2,
              max_divergence=1, max_chisq=1.4, threshold=2.0,
              gamma_initial=10.0, **solver_cfg(fresh))
    calls = []
    cells = dict(zip(s.solve.__code__.co_freevars, s.solve.__closure__))
    cells["orig_solve_func"].cell_contents = \
        lambda *args: calls.append(args) or True
    return s, calls


# Origin: plan FT9 step 5. With no arguments the wrapper passes the
# creator's initial guess, a priori and covariance to the solver's solve (the
# solver's own solve is replaced by a recorder here: a real one is a whole
# retrieval).
def test_legacy_connor_solver_solve_wrapper_passes_the_creators_values(fresh):
    s, calls = legacy_solver_with_recorded_solve(fresh)
    assert s.solve() is True
    assert len(calls) == 1 and len(calls[0]) == 3
    np.testing.assert_array_equal(calls[0][0], fresh["initial_guess"])
    np.testing.assert_array_equal(calls[0][1], fresh["a_priori"])
    np.testing.assert_array_equal(calls[0][2], fresh["covariance"])


# Origin: plan FT9 step 5. F0 step 9, bug 174: the wrapper
# (retrieval.py:340-341) called the solver's solve with NO arguments when it
# was given three, which the C++ solve (three required arguments) refuses
# with a TypeError; the values given are passed on, in the C++ order
# (initial guess, a priori, covariance), given by keyword or by position.
def test_legacy_connor_solver_solve_wrapper_passes_given_arguments(fresh):
    s, calls = legacy_solver_with_recorded_solve(fresh)
    x, xa, cov = np.full(2, 3.0), np.full(2, 4.0), 5 * np.eye(2)
    assert s.solve(covariance=cov, initial_guess=x, a_priori=xa) is True
    assert s.solve(x, xa, cov) is True
    assert s.solve(x, xa, covariance=cov) is True
    assert len(calls) == 3
    for c in calls:
        assert len(c) == 3
        assert c[0] is x and c[1] is xa and c[2] is cov
    with pytest.raises(TypeError):
        s.solve(x, xa)
    with pytest.raises(TypeError):
        s.solve(x, xa, cov, initial_guess=x)
