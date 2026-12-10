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


class FakeComponent(object):
    '''Stands in for a SubStateVectorObserver in the covariance and
    component selection creators.'''
    def __init__(self, name, size=2, state_mapping=None):
        self.sub_state_identifier = name
        self.sub_state_vector_values = type(
            "Values", (), {"value": np.ones(size)})()
        if state_mapping is not None:
            self.state_mapping = state_mapping


# Origin: plan FT5 (A15): the processed example shows what the three
# creators of a retrieval produce together
def test_nlls_retrieval(fresh):
    ret = build(creator.retrieval.NLLSRetrieval, store=fresh,
                retrieval_components=fresh["retrieval_components"],
                state_vector=fresh["state_vector"],
                initial_guess=fresh["initial_guess"],
                a_priori=fresh["a_priori"], covariance=fresh["covariance"],
                solver=fresh["solver"])
    assert isinstance(ret, creator.base.ConfigDict)
    assert sorted(ret.keys()) == ["a_priori", "covariance", "initial_guess",
                                  "retrieval_components", "solver",
                                  "state_vector"]
    assert ret["solver"] is fresh["solver"]
    assert ret["initial_guess"].shape == ret["a_priori"].shape
    assert ret["covariance"].shape == (ret["a_priori"].shape[0],) * 2


# Origin: plan FT5 (A15, A16): the base creator takes dict, state vector
# and a one dimensional initial guess
def test_retrieval_base_creator(fresh):
    c = make(creator.retrieval.RetrievalBaseCreator, store={},
             retrieval_components=fresh["retrieval_components"],
             state_vector=fresh["state_vector"],
             initial_guess=fresh["initial_guess"])
    ret = c.create()
    assert sorted(ret.keys()) == ["initial_guess", "retrieval_components",
                                  "state_vector"]
    # it also saves them in the common store, for the creators after it
    assert c.common_store["state_vector"] is fresh["state_vector"]
    with pytest.raises(param.ParamError):
        build(creator.retrieval.RetrievalBaseCreator,
              retrieval_components=fresh["retrieval_components"],
              state_vector=fresh["state_vector"],
              initial_guess=np.zeros((2, 2)))
    with pytest.raises(param.ParamError):
        build(creator.retrieval.RetrievalBaseCreator,
              retrieval_components=[1],
              state_vector=fresh["state_vector"],
              initial_guess=fresh["initial_guess"])


# Origin: plan FT5 (A15): the components are the sub state vector
# observers the creator was sent
def test_sv_observer_components_select_and_order(lam):
    names = list(lam["retrieval_components"].keys())

    def select(**kw):
        c = make(creator.retrieval.SVObserverComponents, **kw)
        for name in names:
            c.receive(FakeComponent(name))
        return list(c.create().keys())
    assert select() == names
    # An include list is a regular expression; a name without a slash
    # must match after one ("O3" does not match "HNO3")
    assert select(include=["H2O", "surface_pressure"]) == [
        "absorber_scaled/H2O", "surface_pressure"]
    assert select(exclude=["dispersion", "aerosol", "CO2"]) == [
        "absorber_scaled/H2O", "surface_pressure", "temperature_offset",
        "ground/lambertian"]
    # Alternative names
    assert select(include=["TATM"]) == ["temperature_offset"]
    assert select(exclude=["TATM"]) == [n for n in names
                                        if n != "temperature_offset"]
    # Order puts the listed ones first, in the listed order
    out = select(order=["dispersion", "surface_pressure"])
    assert out[:4] == ["dispersion/A-Band", "dispersion/WC-Band",
                       "dispersion/SC-Band", "surface_pressure"]
    assert sorted(out) == sorted(names)
    assert isinstance(creator.retrieval.SVObserverComponents({}).create(),
                      creator.types.RetrievalComponents)


# Origin: plan FT5 (A15): only observers with state values are kept
def test_sv_observer_components_receive_filter():
    c = make(creator.retrieval.SVObserverComponents)
    c.receive(object())
    c.receive(FakeComponent("empty", size=0))
    c.receive(FakeComponent("kept", size=1))
    assert list(c.retrieval_components.keys()) == ["kept"]


# Origin: plan FT5 (A15): a creator registered to receive is sent the
# objects other creators make, by type
def test_sv_observer_components_registered_by_type(lam):
    c = make(creator.retrieval.SVObserverComponents)
    assert c in creator_base.subscribed_observers[rf.SubStateVectorObserver]
    # __call__ dispatches the result of a creator to the ones registered
    producer = make(creator.atmosphere.PressureSigma, surface_pressure=1000.0,
                    a_coeff=np.zeros(3), b_coeff=np.array([0.0, 0.5, 1.0]))
    p = producer()
    assert list(c.retrieval_components.values())[0].is_same_ptr(p)


# Origin: plan FT5 (A15)
def test_state_vector_creator(lam):
    # Components that are not attached to a state vector yet
    p = rf.PressureSigma(np.array([0.0, 0.0, 0.0]),
                         np.array([0.0, 0.5, 1.0]), 1000.0)
    g = rf.GroundLambertian(np.array([[0.1, 0.0], [0.2, 0.0], [0.3, 0.0]]),
                            lam["band_reference"],
                            creator.util.as_vector_string(
                                ["A-Band", "WC-Band", "SC-Band"]))
    c = make(creator.retrieval.StateVector, store={},
             retrieval_components={"pressure": p, "ground": g})
    sv = c.create()
    assert isinstance(sv, rf.StateVector)
    assert sv.observer_claimed_size == 1 + 6
    assert len(sv.state_vector_name) == 7


# Origin: plan FT5 (A15): the creator keeps the observers that are not
# retrieval components (the ones without a sub state identifier), once
def test_state_vector_creator_receive(lam):
    c = make(creator.retrieval.StateVector, store={},
             retrieval_components={})
    c.receive(lam["instrument"])
    assert len(c.sv_observers) == 1
    assert c.sv_observers[0] is lam["instrument"]
    c.receive(lam["pressure"])  # a sub state vector observer: not added
    c.receive(lam["instrument"])
    assert len(c.sv_observers) == 1
    # and attaches them after the components
    sv = c.create()
    assert isinstance(sv, rf.StateVector)


# Origin: plan FT5 (A15, A16)
def test_initial_guess_from_sv(fresh):
    sv = fresh["state_vector"]
    ig = build(creator.retrieval.InitialGuessFromSV,
               retrieval_components=fresh["retrieval_components"],
               state_vector=sv)
    assert ig.shape == (sv.observer_claimed_size,)
    assert ig == approx(fresh["initial_guess"])
    with pytest.raises(param.ParamError, match="No initial guess"):
        build(creator.retrieval.InitialGuessFromSV, retrieval_components={},
              state_vector=sv)
    with pytest.raises(ValueError, match="does not match"):
        build(creator.retrieval.InitialGuessFromSV,
              retrieval_components={"x": FakeComponent("x", 2)},
              state_vector=sv)


# Origin: plan FT5 (A15)
def test_apriori_from_ig():
    ig = np.array([1.0, 2.0])
    assert build(creator.retrieval.AprioriFromIG, initial_guess=ig) is ig
    with pytest.raises(param.ParamError):
        build(creator.retrieval.AprioriFromIG, initial_guess=[1.0, 2.0])


# Origin: plan FT5 (A15, A16)
def test_covariance_by_component():
    rc = {"a": FakeComponent("a"), "b": FakeComponent("b", 3)}
    values = {"a": np.eye(2) * 2.0, "b": np.eye(3) * 3.0}
    c = build(creator.retrieval.CovarianceByComponent,
              retrieval_components=rc, values=values)
    assert c.shape == (5, 5)
    # block diagonal, in the order of the components
    assert np.diag(c) == approx([2, 2, 3, 3, 3])
    assert c[0, 2] == 0.0


# Origin: plan FT5 (A15): a component retrieved at some indexes only gets
# the corresponding part of a larger covariance
def test_covariance_by_component_subset():
    mapping = rf.StateMappingAtIndexes(np.array([True, False, True]))
    rc = {"a": FakeComponent("a", 2, mapping)}
    full = np.array([[1.0, 0.1, 0.2], [0.1, 5.0, 0.3], [0.2, 0.3, 3.0]])
    c = build(creator.retrieval.CovarianceByComponent,
              retrieval_components=rc, values={"a": full})
    assert c == approx(np.array([[1.0, 0.2], [0.2, 3.0]]))


# Origin: plan FT5 (A15): the covariances of one step are stored for the
# next
def test_covariance_by_component_interstep_storage():
    rc = {"a": FakeComponent("a")}
    storage = {}
    build(creator.retrieval.CovarianceByComponent, retrieval_components=rc,
          values={"a": np.eye(2)}, interstep_storage=storage)
    assert list(storage.keys()) == ["a"]
    # once there, the storage and not the values are used
    storage["a"] = np.eye(2) * 7.0
    c = build(creator.retrieval.CovarianceByComponent,
              retrieval_components=rc, values={"a": np.eye(2)},
              interstep_storage=storage)
    assert c == approx(np.eye(2) * 7.0)


@pytest.mark.parametrize("value,message", [
    (None, "missing data"),
    ([[1.0, 0.0], [0.0, 1.0]], "must be a numpy array"),
    (np.ones(3), "must be 2"),
    (np.ones((2, 3)), "square"),
    (np.array([[1.0, 0.0], [0.0, -1.0]]), "positive definite")])
# Origin: plan FT5 (A16): the checks of a covariance
def test_covariance_by_component_errors(value, message):
    values = {} if value is None else {"a": value}
    with pytest.raises(param.ParamError, match=message):
        build(creator.retrieval.CovarianceByComponent,
              retrieval_components={"a": FakeComponent("a")}, values=values)


def solver_cfg(fresh):
    return dict(l1b=fresh["l1b"], instrument=fresh["instrument"],
                forward_model=fresh["forward_model"],
                state_vector=fresh["state_vector"],
                initial_guess=fresh["initial_guess"],
                a_priori=fresh["a_priori"], covariance=fresh["covariance"])


# Origin: plan FT5 (A15)
def test_legacy_connor_solver(fresh):
    s = build(creator.retrieval.LegacyConnorSolver, max_iteration=2,
              max_divergence=1, max_chisq=1.4, threshold=2.0,
              gamma_initial=10.0, **solver_cfg(fresh))
    assert isinstance(s, rf.ConnorSolver)
    # solve takes no arguments or none of the three it needs (the wrapper
    # uses the creator's)
    with pytest.raises(Exception, match="Wrong number of arguments"):
        s.solve(a=1)
    with pytest.raises(param.ParamError):
        build(creator.retrieval.LegacyConnorSolver, max_iteration=2.5,
              max_divergence=1, max_chisq=1.4, threshold=2.0,
              gamma_initial=10.0, **solver_cfg(fresh))


# Origin: plan FT5 (A15, A16): the problem of the MAP solvers
def test_max_a_posteriori_base(fresh):
    c = make(creator.retrieval.MaxAPosterioriBase, max_cost_function_calls=5,
             **solver_cfg(fresh))
    p = c.opt_problem()
    assert isinstance(p, rf.NLLSMaxAPosteriori)
    assert p.parameters == approx(fresh["initial_guess"])
    c.init_state_vector()
    cfg = solver_cfg(fresh)
    cfg["covariance"] = np.eye(3)
    with pytest.raises(param.ParamError, match="number of rows"):
        make(creator.retrieval.MaxAPosterioriBase,
             max_cost_function_calls=5, **cfg).opt_problem()


# Origin: plan FT5 (A15)
def test_nlls_solver_gsllmsder(fresh):
    s = build(creator.retrieval.NLLSSolverGSLLMSDER,
              max_cost_function_calls=5, dx_tol_abs=1e-6, dx_tol_rel=1e-6,
              g_tol_abs=1e-6, **solver_cfg(fresh))
    assert isinstance(s, rf.NLLSSolverGSLLMSDER)
    assert isinstance(s, rf.NLLSSolver)


# Origin: plan FT5 (A15)
def test_nlls_solver_gsllmder(fresh):
    s = build(creator.retrieval.NLLSSolverGSLLMDER,
              max_cost_function_calls=5, dx_tol_abs=1e-6, dx_tol_rel=1e-6,
              g_tol_abs=1e-6, **solver_cfg(fresh))
    assert isinstance(s, rf.NLLSSolverGSLLMDER)


# Origin: plan FT5 (A15)
def test_connor_solver_map(fresh):
    s = build(creator.retrieval.ConnorSolverMAP, max_cost_function_calls=5,
              threshold=2.0, max_iteration=2, max_divergence=1,
              max_chisq=1.4, gamma_initial=10.0, **solver_cfg(fresh))
    assert isinstance(s, rf.ConnorSolverMAP)


# Origin: plan FT5 (A15): optional options keep the C++ defaults
def test_nlls_solver_lm(fresh):
    s = build(creator.retrieval.NLLSSolverLM, max_cost_function_calls=5,
              max_iteration=3, **solver_cfg(fresh))
    assert isinstance(s, rf.NLLSSolverLM)
    s = build(creator.retrieval.NLLSSolverLM, max_cost_function_calls=5,
              max_iteration=3, min_W=1e-3, tr_rad_tol=1e-3, tr_rad=2.0,
              cr_ratio_tol=0.5, verbose=False, **solver_cfg(fresh))
    assert isinstance(s, rf.NLLSSolverLM)


def legacy_solver_with_recorded_solve(fresh):
    s = build(creator.retrieval.LegacyConnorSolver, max_iteration=2,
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
