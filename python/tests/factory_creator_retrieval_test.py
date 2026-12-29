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


# Origin: review pass 1 of 2026-12, P2: a name was anchored at its start only,
# so "CO" was also "CO2"
def test_sv_observer_components_whole_names():
    names = ["absorber_levels/linear/CO2", "absorber_levels/linear/CO", "absorber_levels/linear/N2O",
             "absorber_levels/linear/N2", "ground/lambertian"]

    def select(**kw):
        c = make(creator.retrieval.SVObserverComponents, **kw)
        for name in names:
            c.receive(FakeComponent(name))
        return [name.split("/")[-1] for name in c.create()]
    assert select(include=["CO"]) == ["CO"]
    assert select(include=["N2", "CO2"]) == ["CO2", "N2"]
    assert select(exclude=["CO"]) == ["CO2", "N2O", "N2", "lambertian"]
    assert select(order=["CO", "N2"]) == ["CO", "N2", "CO2", "N2O", "lambertian"]
    # what isn't a component's whole name is still a regular expression
    assert select(include=["CO.?$"]) == ["CO2", "CO"]
    assert select(include=["ground"]) == ["lambertian"]
