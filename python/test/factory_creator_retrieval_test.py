from test_support import *
from test_support.creator_support import *


def fresh_store():
    '''A processed lambertian configuration of its own: the solver
    creators change the state vector, and a component can be attached to
    one state vector only.'''
    top = creator.base.SaveToCommon(example_config("lambertian"))
    top()
    return top.common_store


@pytest.fixture(scope="module")
def fresh():
    return fresh_store()


def solver_cfg(fresh):
    return dict(l1b=fresh["l1b"], instrument=fresh["instrument"],
                forward_model=fresh["forward_model"],
                state_vector=fresh["state_vector"],
                initial_guess=fresh["initial_guess"],
                a_priori=fresh["a_priori"], covariance=fresh["covariance"])


def legacy_solver_with_recorded_solve(fresh):
    s = build(creator.retrieval.LegacyConnorSolver, max_iteration=2,
              max_divergence=1, max_chisq=1.4, threshold=2.0,
              gamma_initial=10.0, **solver_cfg(fresh))
    calls = []
    cells = dict(zip(s.solve.__code__.co_freevars, s.solve.__closure__))
    cells["orig_solve_func"].cell_contents = \
        lambda *args: calls.append(args) or True
    return s, calls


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
