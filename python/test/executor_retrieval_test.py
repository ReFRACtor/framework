# End to end: a whole retrieval driven from Python through the executor,
# the way bin/run_rf_config.py does (plan FT5, DR7).
import re
import subprocess
import sys

from netCDF4 import Dataset, chartostring

from test_support import *
from test_support.creator_support import example_config
from refractor.framework import StrategyExecutor, StateMappingAtIndexes
from refractor.framework.executor.configuration_interface import \
    ConfigurationCreator


# Origin: plan FT9 step 5. A configuration made of plain python objects,
# enough for the executor's own logic (the order of its calls, the covariance
# bookkeeping) without a retrieval behind it.
class FakeStateVector:
    def __init__(self, calls):
        self.calls = calls
        self.state = np.array([1.0, 2.0, 3.0])

    def update_state(self, state, cov=None):
        self.calls.append(("sv.update_state", np.array(state), cov))

    def clear_observers(self):
        self.calls.append(("sv.clear_observers",))

    def __str__(self):
        return "fake state vector"


class FakeMaxAPosteriori:
    a_posteriori_covariance = np.eye(3) * 5.0


class FakeProblem:
    max_a_posteriori = FakeMaxAPosteriori()


class FakeSolver:
    def __init__(self, calls):
        self.calls = calls
        self.problem = FakeProblem()

    def solve(self):
        self.calls.append(("solve",))


class FakeConfig:
    def __init__(self, solver=True, state_vector=True, components=None):
        self.calls = []
        self.state_vector = FakeStateVector(self.calls) if state_vector else None
        self.solver = FakeSolver(self.calls) if solver else None
        self.retrieval_components = components

    def attach_logging(self):
        self.calls.append(("attach_logging",))

    def attach_output(self, output, step_index, simulation):
        self.calls.append(("attach_output", output, step_index, simulation))

    def set_initial_guess(self):
        self.calls.append(("set_initial_guess",))

    def radiance_all(self):
        self.calls.append(("radiance_all",))

    def retrieval_step_completed(self, step_index):
        self.calls.append(("step_completed", step_index))

    def retrieval_completed(self):
        self.calls.append(("completed",))


# Origin: plan FT9 step 5. F0 step 9, bug 170: update_covariance checked
# `not hasattr(solver, "problem") and not hasattr(solver.problem,
# "max_a_posteriori")` (strategy_executor.py:120): with `and` a solver that
# has no problem at all raised AttributeError from `solver.problem` instead of
# logging "Solver is not using MaxAPosteriori problem" and returning, as
# intended (and as the same method does for the other missing pieces). A
# problem that is not a MAP one gets the same message.
def test_strategy_executor_update_covariance_solver_without_problem(caplog):
    cfg = FakeConfig(components={})
    del cfg.solver.problem
    e = StrategyExecutor(config_inst=cfg)
    e.covariance_storage = {"a": np.eye(2)}
    with caplog.at_level("ERROR"):
        e.update_covariance(cfg)
    assert "Solver is not using MaxAPosteriori problem" in caplog.text
    caplog.clear()
    cfg.solver.problem = object()
    with caplog.at_level("ERROR"):
        e.update_covariance(cfg)
    assert "Solver is not using MaxAPosteriori problem" in caplog.text


# Origin: plan FT5 (DR7); F0 step 9a, bug 55. The example configurations
# could not be run by the executor as they were. ConfigurationCreator
# captures the solver with ObjectCapture(IterativeSolver), but
# LegacyConnorSolver (their solver then) makes a ConnorSolver, which is not
# an IterativeSolver, so config.solver was None and
# StrategyExecutor.run_solver raised "Solver object was not defined in
# configuration". The examples now use ConnorSolverMAP.
def test_example_configuration_solver_is_captured():
    c = ConfigurationCreator(config_dict=example_config("lambertian"))
    assert isinstance(c.solver, rf.ConnorSolverMAP)
    assert isinstance(c.solver, rf.IterativeSolver)
    assert c.state_vector is not None
    assert c.initial_guess.shape == c.a_priori.shape
