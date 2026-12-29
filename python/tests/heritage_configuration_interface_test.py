# Tests of refractor.framework.heritage.configuration_interface: the
# interface's defaults, the choice of a configuration class or function, and
# ConfigurationCreator's properties and output attachment. Plan FT9 step 5.
import pytest

pytest.importorskip("netCDF4")

from types import SimpleNamespace as NS

import numpy as np
import pytest

import refractor.framework as rf
from refractor.framework.heritage import LegacyConnorSolver, StrategyExecutor
from refractor.framework.heritage.configuration_interface import (
    ConfigurationInterface, ConfigurationCreator)
from netCDF4 import Dataset
from refractor.framework.factory import creator

from test_support import *
from heritage_strategy_executor_test import config_file, example_config_file


class Minimal(ConfigurationInterface):
    def __init__(self, solver=None, **kwargs):
        self.kwargs = kwargs
        self._solver = solver
        self._sv = rf.StateVector()

    state_vector = property(lambda self: self._sv)
    solver = property(lambda self: self._solver)

    def set_initial_guess(self):
        return ConfigurationInterface.set_initial_guess(self)

    def radiance_all(self):
        return ConfigurationInterface.radiance_all(self)


# Origin: plan FT9 step 5. The abstract members have empty bodies, reached
# through super(); the optional hooks do nothing.
def test_interface_defaults():
    with pytest.raises(TypeError, match="abstract"):
        ConfigurationInterface()
    c = Minimal()
    assert ConfigurationInterface.state_vector.fget(c) is None
    assert ConfigurationInterface.solver.fget(c) is None
    assert c.set_initial_guess() is None
    assert c.radiance_all() is None
    assert c.attach_output(None, 0) is None
    assert c.attach_output(None, 0, simulation=True) is None
    assert c.retrieval_step_completed(0) is None
    assert c.retrieval_completed() is None


# Origin: plan FT9 step 5. The default logging attaches a SolverIterationLog
# to the solver, if there is one.
def test_interface_attach_logging():
    c = Minimal()
    c.attach_logging()
    added = []
    solver = NS(add_observer_and_keep_reference=added.append)
    c = Minimal(solver=solver)
    c.attach_logging()
    assert len(added) == 1
    assert isinstance(added[0], rf.SolverIterationLog)


# Origin: plan FT9 step 5. A configuration module with a class is made with
# the strategy's keywords; with a function, a ConfigurationCreator is.
def test_create_configuration_instance_class_and_function(tmp_path, monkeypatch):
    f = tmp_path / "class_config.py"
    f.write_text(
        "from refractor.framework.config import refractor_config\n"
        "from refractor.framework.heritage.configuration_interface import "
        "ConfigurationInterface\n"
        "@refractor_config\n"
        "class Config:\n"
        "    def __init__(self, **kwargs):\n"
        "        self.kwargs = kwargs\n")
    e = StrategyExecutor(str(f), config_args=["x"])
    c = e.config_instance(step=2)
    assert c.kwargs == {"config_args": ["x"], "step": 2}

    made = []
    monkeypatch.setattr(
        "refractor.framework.heritage.configuration_interface."
        "ConfigurationCreator",
        lambda func, **kw: made.append((func, kw)) or "creator")
    f2 = tmp_path / "func_config.py"
    f2.write_text(
        "from refractor.framework.config import refractor_config\n"
        "@refractor_config\n"
        "def config(**kwargs):\n"
        "    return {}\n")
    e = StrategyExecutor(str(f2))
    assert e.config_instance(step=1) == "creator"
    assert made[0][0].__name__ == "config"
    assert made[0][1] == {"config_args": None, "step": 1}


@pytest.fixture(scope="module")
def creator_config(tmp_path_factory):
    tmp_path = tmp_path_factory.mktemp("creator_config")
    cfg = tmp_path / "small_config.py"
    cfg.write_text(config_file % {"example": example_config_file})
    e = StrategyExecutor(str(cfg))
    return e.config_instance()


# Origin: plan FT9 step 5. The properties of a ConfigurationCreator for the
# lambertian example (24 samples of the A band): what it captured from the
# configuration and the solver's problem.
def test_configuration_creator_properties(creator_config, snapshot):
    c = creator_config
    assert isinstance(c, ConfigurationCreator)
    assert isinstance(c.atmosphere, rf.RtAtmosphere)
    assert isinstance(c.forward_model, rf.ForwardModel)
    assert isinstance(c.l1b, rf.Level1b)
    assert isinstance(c.state_vector, rf.StateVector)
    assert isinstance(c.solver, rf.IterativeSolver)
    assert isinstance(c.retrieval_components, creator.types.RetrievalComponents)
    assert c.file_config.retrieval.initial_guess.shape == (47,)
    variance = np.diag(c.a_priori_covariance)
    snapshot("initial_guess", c.initial_guess, scale=np.sqrt(variance))
    snapshot("a_priori", c.a_priori, scale=np.sqrt(variance))
    snapshot("a_priori_covariance_diagonal", variance, scale=variance)
    assert c.a_priori_covariance.shape == (47, 47)
    assert isinstance(c.observation, rf.Observation)
    snapshot("state_vector_names", "\n".join(c.state_vector.state_vector_name))


# Origin: plan FT9 step 5
def test_configuration_creator_set_initial_guess(creator_config):
    c = creator_config
    c.state_vector.update_state(c.state_vector.state * 0 + 1.0)
    c.set_initial_guess()
    np.testing.assert_allclose(c.state_vector.state,
                               c.file_config.retrieval.initial_guess)


# Origin: F0 step 9a, bug 55 (ruling 1b). A ConnorSolver (what
# LegacyConnorSolver makes, the examples' solver until then) is not an
# IterativeSolver: the executor neither captured nor could drive it, and
# config.solver was None. ConfigurationCreator now refuses one and names
# ConnorSolverMAP; the creator itself still makes it (the fixture writer
# and factory_creator_retrieval_test use it).
def test_configuration_creator_refuses_connor_solver():
    from test_support.creator_support import example_config
    d = example_config("lambertian")
    d["retrieval"]["solver"] = {
        "creator": LegacyConnorSolver,
        "max_iteration": 7, "max_divergence": 2, "max_chisq": 1.4,
        "threshold": 2.0, "gamma_initial": 10.0}
    with pytest.raises(TypeError, match="ConnorSolverMAP"):
        ConfigurationCreator(config_dict=d)


class FakeObservable:
    def __init__(self):
        self.observers = []

    def add_observer_and_keep_reference(self, o):
        self.observers.append(o)


class FakeL1b:
    def number_spectrometer(self):
        return 0


def creator_with(**parts):
    c = ConfigurationCreator.__new__(ConfigurationCreator)
    names = dict(atmosphere=None, forward_model=FakeObservable(), solver=None,
                 state_vector=None, l1b=None, retrieval_components=None)
    names.update(parts)
    c.config_inst = NS(**names)
    return c


# Origin: plan FT9 step 5. attach_output: nothing without an output file;
# the radiance output always; the observation output with a level 1b and
# a solver; atmosphere and state vector outputs by simulation or retrieval.
def test_configuration_creator_attach_output_branches(tmp_path):
    c = creator_with()
    assert c.attach_output(None, 0) is None
    assert c.forward_model.observers == []
    with Dataset(str(tmp_path / "a.nc"), "w") as out:
        c.attach_output(out, 0)
        assert len(c.forward_model.observers) == 1
        assert isinstance(c.forward_model.observers[0],
                          rf.ObserverPtrNamedSpectrum)
        solver = FakeObservable()
        c = creator_with(l1b=FakeL1b(), solver=solver)
        c.attach_output(out, 0)
        assert len(solver.observers) == 1
        assert "Observation" in out.groups
        assert isinstance(solver.observers[0], rf.ObserverIterativeSolver)


# Origin: plan FT9 step 5. The atmosphere and state vector outputs are the
# simulation ones without a solver or when simulating, the retrieval ones
# (observers of the solver) otherwise.
@pytest.mark.parametrize("solver,simulation,group,observers", [
    (False, False, "Simulation/Step_1", 0),
    (True, True, "Simulation/Step_1", 0),
    (True, False, None, 3)])
def test_configuration_creator_attach_output_atmosphere_and_state_vector(
        tmp_path, solver, simulation, group, observers):
    from heritage_output_test import fake_atmosphere, FakeStateVector
    s = FakeObservable() if solver else None
    c = creator_with(atmosphere=fake_atmosphere(None), solver=s,
                     state_vector=FakeStateVector())
    with Dataset(str(tmp_path / "a.nc"), "w") as out:
        c.attach_output(out, 0, simulation)
        assert len(c.forward_model.observers) == 1
        if solver:
            assert len(s.observers) == observers
        if group:
            assert "Atmosphere" in out[group].groups
            assert "StateVector" in out[group].groups
        else:
            # atmosphere, solver and state vector outputs, in that order
            assert [type(o).__name__ for o in s.observers] == [
                "AtmosphereOutputRetrieval", "SolverIterationOutput",
                "StateVectorOutputRetrieval"]
            assert "Simulation" not in out.groups
