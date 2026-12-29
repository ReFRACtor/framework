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


# A retrieval of two parameters whose initial guess is not the a priori: a
# mildly non linear model, in Python so that it can note the state of each call
_map_matrix = np.array([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, -1.0], [2.0, 1.0]])
_map_unit = rf.Unit("W / cm^2 / sr / cm^-1")
_map_truth = np.array([3.0, 5.0])
_map_apriori = np.array([1.0, 1.0])
_map_initial_guess = np.array([2.9, 5.2])


def _map_domain():
    return rf.SpectralDomain(np.linspace(12900.0, 13000.0, 5), rf.Unit("cm^-1"))


def _map_radiance(x):
    return _map_matrix @ (x + 0.02 * x**3)


class _MapState(rf.GenericStateImpBase):
    def __init__(self):
        super().__init__()
        self.init(_map_apriori, rf.StateMappingLinear())

    def state_vector_name_i(self, i):
        return f"x{i}"


class _MapForwardModel(rf.ForwardModel):
    def __init__(self, state):
        super().__init__()
        self.state = state
        self.states_seen = []
        self.spectral_grid = None

    def _v_num_channels(self):
        return 1

    def spectral_domain(self, i):
        return _map_domain()

    def setup_grid(self):
        pass

    def radiance(self, i, skip_jacobian=False):
        x = self.state.mapped_state
        self.states_seen.append(x.value.copy())
        rad = _map_radiance(x.value)
        if not skip_jacobian and x.jacobian.size > 0:
            jac = _map_matrix @ np.diag(1 + 0.06 * x.value**2) @ x.jacobian
            rad = rf.ArrayAd_double_1(rad, jac)
        return rf.Spectrum(_map_domain(), rf.SpectralRange(rad, _map_unit))


class _MapObservation(rf.Observation):
    def _v_num_channels(self):
        return 1

    def spectral_domain(self, i):
        return _map_domain()

    def radiance(self, i, skip_jacobian=False):
        return rf.Spectrum(_map_domain(), rf.SpectralRange(
            _map_radiance(_map_truth), _map_unit, np.full(5, 0.01)))


_gsl_options = {"max_cost_function_calls": 30, "dx_tol_abs": 1e-9, "dx_tol_rel": 1e-9, "g_tol_abs": 1e-9}


# Origin: review pass 1 of 2026-12, P1: init_state_vector put the a priori in
# the state vector after the problem had been given the initial guess, and the
# problem doesn't see that, so the solver's first residual and Jacobian were
# those of the a priori. It shows only if the two differ.
@pytest.mark.parametrize("name,options", [
    ("NLLSSolverGSLLMSDER", _gsl_options),
    ("NLLSSolverGSLLMDER", _gsl_options),
    ("NLLSSolverLM", {"max_cost_function_calls": 30, "max_iteration": 30}),
    ("ConnorSolverMAP", {"max_cost_function_calls": 30, "threshold": 1e-3, "max_iteration": 20, "max_divergence": 5,
                         "max_chisq": 1.4, "gamma_initial": 0.0})])
def test_map_solver_starts_at_the_initial_guess(monkeypatch, name, options):
    monkeypatch.setattr(rf, "ObservationLevel1b", lambda *args: _MapObservation())

    class SolverCreator(getattr(creator.retrieval, name)):
        l1b = param.AnyValue()
        instrument = param.AnyValue()

    # ConnorSolverMAP scales the state by the a priori sigma and back. If that
    # changes the last bit the point counts as new, which would hide the fault
    sigma = 10.0
    assert np.array_equal(_map_initial_guess / sigma * sigma, _map_initial_guess)

    state = _MapState()
    sv = rf.StateVector()
    sv.add_observer_and_keep_reference(state)
    fm = _MapForwardModel(state)
    solver = build(SolverCreator, l1b=None, instrument=None, forward_model=fm, state_vector=sv,
                   initial_guess=_map_initial_guess, a_priori=_map_apriori,
                   covariance=np.eye(2) * sigma**2, **options)
    assert sv.state == approx(_map_initial_guess)
    fm.states_seen.clear()
    solver.solve()
    assert fm.states_seen[0] == approx(_map_initial_guess)
    assert solver.status_str == "SUCCESS"
    assert solver.accepted_points[-1] == approx(_map_truth, abs=1e-3)
