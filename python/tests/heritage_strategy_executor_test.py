# End to end: a whole retrieval driven from Python through the executor,
# the way the program run_rf_config does (plan FT5, DR7).
import pytest

pytest.importorskip("netCDF4")

import re
import subprocess
import sysconfig

from netCDF4 import Dataset, chartostring

from test_support import *
from test_support.creator_support import example_config
from refractor.framework import StateMappingAtIndexes
from refractor.framework.heritage import StrategyExecutor
from refractor.framework.heritage.configuration_interface import \
    ConfigurationCreator

# The installed program (the entry point in pyproject.toml.in)
run_rf_config = os.path.join(sysconfig.get_path("scripts"), "run_rf_config")

# A configuration file of the kind run_rf_config takes: the lambertian
# example with a small spectral window (24 samples of the A band, a high
# resolution spacing of 0.05 cm^-1) so that the retrieval takes about half a
# minute in a Debug build instead of hours, and the example's Connor
# solver on the MAP problem with 2 iterations instead of 7.
# The window is the A band's samples 174 to 197 (13141.1 to 13147.6 cm^-1),
# with an ILS half width of 6e-5 um (about 1 cm^-1) instead of 4.09e-4 um
# (about 7), and the other two bands are left out (a window that holds no
# sample): the reduced ABSCO tables of test/unit/data/in/absco, the default
# abscodir, have the A band only from 13139.14 to 13149.13 cm^-1 and almost
# nothing of the other two, and the window with the ILS around it has to fit
# in there. Both table sets give the same costs (19001 and 260).
config_file = """
import numpy as np
from refractor import framework as rf
from refractor.framework.executor import load_config_module, find_config_function
from refractor.framework.config import refractor_config
from refractor.framework.factory import creator

@refractor_config
def config(**kwargs):
    d = find_config_function(load_config_module("%(example)s"))()
    d["spec_win"]["window_ranges"]["value"] = np.array(
        [[[174., 197.]], [[-2., -1.]], [[-2., -1.]]])
    d["instrument"]["ils_half_width"]["value"] = np.array(
        [0.00006, 0.00108, 0.0014])
    d["spectrum_sampling"]["high_res_spacing"] = rf.DoubleWithUnit(
        0.05, "cm^-1")
    d["retrieval"]["solver"] = {
        "creator": creator.retrieval.ConnorSolverMAP,
        "max_cost_function_calls": 6, "threshold": 2.0,
        "max_iteration": 2, "max_divergence": 2, "max_chisq": 1.4,
        "gamma_initial": 10.0}
    return d
"""




def group_names(g, prefix=""):
    names = []
    for n, c in g.groups.items():
        names.append(prefix + n)
        names += group_names(c, prefix + n + "/")
    return names


example_config_file = os.path.realpath(os.path.join(
    os.path.dirname(__file__),
    "../../test/unit/config/lambertian_example_config.py"))


# Origin: plan FT5 (DR7), made a module fixture for plan FT9 step 5, so the
# one retrieval of about 30 seconds in a Debug build serves the test of its
# log and the tests of its output file. There is no pytest marker for long
# tests in the repository (no conftest.py, and pytest.ini defines no markers).
# Changed 2026-12-08: the configuration (above) was three windows of 31
# samples, outside the wavenumbers of the reduced ABSCO tables, so the test
# passed only with the full tables; it is one window of 24 samples now.
# It runs the program in its own interpreter: the costs are read from its
# log, and a test run before it in the same process can change where the
# logger writes (a logger turned on, logging configured).
@pytest.fixture(scope="module")
def retrieval_run(tmp_path_factory):
    tmp_path = tmp_path_factory.mktemp("retrieval_run")
    cfg = tmp_path / "small_retrieval_config.py"
    cfg.write_text(config_file % {"example": example_config_file})
    out = tmp_path / "retrieval_output.nc"
    r = subprocess.run([run_rf_config, str(cfg),
                        "-o", str(out)], capture_output=True, text=True,
                       timeout=900, cwd=tmp_path)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    return r.stdout + r.stderr, out


# Origin: plan FT5 (DR7).
def test_run_rf_config_retrieval_lowers_the_cost(retrieval_run):
    stdout, out = retrieval_run

    # the solver's log: the cost at the start and after the iteration
    costs = [float(x) for x in re.findall(r"Cost function value: (\S+)",
                                          stdout)]
    assert len(costs) >= 2
    assert costs[-1] < costs[0]
    # a good deal lower: it was about 19000, then about 260
    assert costs[-1] < 0.5 * costs[0]
    assert "Accepted iteration #1" in stdout

    # the output file is netCDF with the observation, and each step's
    # spectra and Jacobians
    assert out.exists() and out.stat().st_size > 100000
    d = Dataset(str(out))
    names = group_names(d)
    assert "Observation/Channel_1" in names
    assert d["Retrieval"]["number_steps"][...] == 1
    assert "Retrieval/Step_1/Initial/Spectrum/Channel_1/Convolved" in names
    conv = d["Retrieval/Step_1/Initial/Spectrum/Channel_1/Convolved"]
    assert conv["radiance"].shape == (24,)
    assert conv["jacobian"].shape == (24, 47)
    assert np.all(np.isfinite(conv["radiance"][:]))
    d.close()


# Origin: plan FT5 (DR7); F0 step 9a, bug 55 (ruling 1a). The example
# configurations could not be run by the executor as they were.
# ConfigurationCreator captures the solver with ObjectCapture(IterativeSolver),
# but LegacyConnorSolver (their solver then) makes a ConnorSolver, which is
# not an IterativeSolver, so config.solver was None and
# StrategyExecutor.run_solver raised "Solver object was not defined in
# configuration". The examples now use ConnorSolverMAP.
def test_example_configuration_solver_is_captured():
    c = ConfigurationCreator(config_dict=example_config("lambertian"))
    assert isinstance(c.solver, rf.ConnorSolverMAP)
    assert isinstance(c.solver, rf.IterativeSolver)
    assert c.state_vector is not None
    assert c.initial_guess.shape == c.a_priori.shape


# Origin: plan FT5 (DR7): the executor's argument checks (they come before
# any configuration is built)
def test_strategy_executor_step_index_checks():
    e = StrategyExecutor(config_inst=object())
    assert e.strategy_list == [{}]
    with pytest.raises(Exception, match="Invalid step index: 1"):
        e.execute_retrieval([1])
    with pytest.raises(Exception, match="Invalid step index: -1"):
        e.execute_simulation([-1])
    e = StrategyExecutor(config_inst=object(), strategy_list=[{}, {"a": 1}])
    assert len(e.strategy_list) == 2


# Origin: plan FT5 (DR7): a strategy file gives the steps, and the output
# file is made when the executor is
def test_strategy_executor_strategy_file_and_output(tmp_path):
    strat = tmp_path / "strategy.py"
    strat.write_text(
        "from refractor.framework.config import strategy_list\n"
        "@strategy_list\n"
        "def strategy():\n"
        "    return [{'step': 1}, {'step': 2}, {'step': 3}]\n")
    out = tmp_path / "out.nc"
    e = StrategyExecutor(config_inst=object(), strategy_filename=str(strat),
                         output_filename=str(out))
    assert e.strategy_list == [{"step": 1}, {"step": 2}, {"step": 3}]
    assert out.exists()
    e.output.close()
    with pytest.raises(Exception, match="Invalid step index: 3"):
        e.execute_retrieval([3])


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


class FakeComponent:
    def __init__(self, mapping, cov):
        self.state_mapping = mapping
        self.statevector_covariance = cov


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


def names(calls):
    return [c[0] for c in calls]


# Origin: plan FT9 step 5
def test_strategy_executor_single_step_retrieval_calls():
    cfg = FakeConfig()
    e = StrategyExecutor(config_inst=cfg)
    e.execute_retrieval()
    assert names(cfg.calls) == ["attach_logging", "attach_output", "solve",
                                "step_completed", "completed",
                                "sv.clear_observers"]
    assert cfg.calls[1] == ("attach_output", None, 0, False)
    # one step needs no covariance bookkeeping
    assert "covariance_storage" not in e.strategy_list[0]


# Origin: plan FT9 step 5. Two steps: the covariances are updated after each,
# retrieval_completed comes after the last step only, and the step keywords
# get the shared covariance storage.
def test_strategy_executor_two_step_retrieval_updates_covariances():
    comps = {"a": FakeComponent(object(), np.full((2, 2), 7.0)),
             "b": FakeComponent(StateMappingAtIndexes(np.array([0, 2])),
                                np.array([[1.0, 2.0], [3.0, 4.0]]))}
    cfg = FakeConfig(components=comps)
    e = StrategyExecutor(config_inst=cfg, strategy_list=[{}, {"k": 1}])
    e.covariance_storage = {"a": np.zeros((2, 2)), "b": np.zeros((3, 3))}
    given = []
    e.config_instance = lambda **keywords: given.append(keywords) or cfg
    e.execute_retrieval()
    n = names(cfg.calls)
    assert n.count("solve") == 2
    assert n.count("completed") == 1
    assert n.index("completed") > n.index("step_completed", n.index(
        "step_completed") + 1)
    assert n.count("sv.update_state") == 2
    upd = [c for c in cfg.calls if c[0] == "sv.update_state"][0]
    np.testing.assert_array_equal(upd[1], [1.0, 2.0, 3.0])
    np.testing.assert_array_equal(upd[2], np.eye(3) * 5.0)
    assert [g["covariance_storage"] is e.covariance_storage for g in given] == [True, True]
    assert given[1]["k"] == 1
    np.testing.assert_array_equal(e.covariance_storage["a"], np.full((2, 2), 7.0))
    np.testing.assert_array_equal(e.covariance_storage["b"],
                       [[1, 0, 2], [0, 0, 0], [3, 0, 4]])
    # only the requested steps run
    cfg.calls.clear()
    e.execute_retrieval([1])
    assert names(cfg.calls).count("solve") == 1
    assert names(cfg.calls).count("completed") == 1
    cfg.calls.clear()
    e.execute_retrieval([0])
    assert names(cfg.calls).count("completed") == 0


# Origin: plan FT9 step 5
def test_strategy_executor_retrieval_indexes():
    e = StrategyExecutor(config_inst=object())
    rc = FakeComponent(StateMappingAtIndexes(np.array([1, 3])), None)
    np.testing.assert_array_equal(e.retrieval_indexes(rc), [1, 3])
    assert e.retrieval_indexes(FakeComponent(object(), None)) is None


# Origin: plan FT9 step 5. The update refuses, with a log line, when what it
# needs isn't there.
@pytest.mark.parametrize("kwargs,storage,message", [
    (dict(components=None), {"a": 1}, "retrieval_components not captured"),
    (dict(components={}, solver=False), {"a": 1},
     "solver or state_vector not defined"),
    (dict(components={}, state_vector=False), {"a": 1},
     "solver or state_vector not defined"),
    (dict(components={}), {}, "No covariances were saved"),
])
def test_strategy_executor_update_covariance_refusals(kwargs, storage, message,
                                                      caplog):
    cfg = FakeConfig(**kwargs)
    e = StrategyExecutor(config_inst=cfg)
    e.covariance_storage = storage
    with caplog.at_level("ERROR"):
        e.update_covariance(cfg)
    assert message in caplog.text
    assert storage is e.covariance_storage


# Origin: plan FT9 step 5: a component with no stored covariance is an error
def test_strategy_executor_update_covariance_unknown_component():
    cfg = FakeConfig(components={"x": FakeComponent(object(), np.eye(2))})
    e = StrategyExecutor(config_inst=cfg)
    e.covariance_storage = {"y": np.eye(2)}
    with pytest.raises(Exception, match="Cannot find covariance for retrieval "
                       "component x"):
        e.update_covariance(cfg)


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


# Origin: plan FT9 step 5
def test_strategy_executor_simulation_calls_and_missing_pieces(tmp_path):
    cfg = FakeConfig()
    out = tmp_path / "sim.nc"
    e = StrategyExecutor(config_inst=cfg, output_filename=str(out),
                         strategy_list=[{}, {}])
    e.execute_simulation([1])
    assert names(cfg.calls) == ["set_initial_guess", "attach_logging",
                                "attach_output", "radiance_all"]
    assert cfg.calls[2][1] is e.output and cfg.calls[2][2:] == (1, True)
    assert not e.output.isopen()
    # the solver and state vector are checked before a retrieval starts
    e = StrategyExecutor(config_inst=FakeConfig(solver=False))
    with pytest.raises(Exception, match="Solver object was not defined"):
        e.execute_retrieval()
    e = StrategyExecutor(config_inst=FakeConfig(state_vector=False))
    with pytest.raises(Exception, match="StateVector object was not defined"):
        e.execute_retrieval()


# Origin: review pass 1 of 2026-12, P22: the file stayed open, unreadable for
# others, until the executor was deleted; the covariances were put in the
# caller's steps
def test_output_file_is_closed_after_each_run(tmp_path):
    out = tmp_path / "out.nc"

    class Executor(StrategyExecutor):
        fail = False

        def run_solver(self, config_inst, step_index=None):
            if self.fail:
                raise RuntimeError("no solution")
            self.output.createDimension(f"run_{len(self.output.dimensions)}", 2)

        def update_covariance(self, config_inst):
            pass

    steps = [{}, {}]
    e = Executor(config_inst=FakeConfig(), output_filename=str(out), strategy_list=steps)
    e.execute_retrieval()
    with Dataset(out) as f:
        assert list(f.dimensions) == ["run_0", "run_1"]
    assert steps == [{}, {}]
    # A second run adds to the file, one that fails closes it too
    e.execute_retrieval([0])
    e.fail = True
    with pytest.raises(RuntimeError, match="no solution"):
        e.execute_retrieval([0])
    with Dataset(out) as f:
        assert list(f.dimensions) == ["run_0", "run_1", "run_2"]


# Origin: plan FT9 step 5. The contents of a netCDF output file, group by
# group, as snapshots: the numbers with a relative tolerance, the text exactly,
# and the variables, their units and the dimensions' sizes as one text.
# (The Monochromatic Jacobian, 175 x 47, is kept as its column sums.)
# The state vector's elements range from a VMR of 1e-4 to a pressure of 1e5, so
# what has one element per state vector element is compared on its own scale:
# the a priori sigma. A profile per gas or aerosol is compared gas by gas.
def snapshot_scale(key, value, sigma):
    name = key.split("__")[-1]
    if key.endswith("StateVector__values"):
        return sigma
    if name == "gradient":
        return 1 / sigma
    if name.startswith("covariance"):
        return covariance_scale(value)
    if name in ("vmr", "gas_number_density_layer", "extinction"):
        return np.max(np.abs(value), axis=1, keepdims=True)
    return None


def snapshot_group(snapshot, d, tol, prefix="", sigma=None):
    if "StateVector" in d.groups:
        sigma = np.sqrt(np.diag(d["StateVector/covariance_a_priori"][:]))
    for name, var in d.variables.items():
        scale = None
        key = (prefix + "/" + name).strip("/").replace("/", "__")
        if var.dtype == np.dtype("S1"):
            value = "\n".join(str(s).strip() for s in
                              chartostring(var[:]).reshape(-1)) + "\n"
        else:
            value = np.ma.filled(var[:].astype(float), np.nan)
            if key.endswith("Monochromatic__jacobian"):
                # The grid's dimension is that of the largest grid of the
                # step. The rows a smaller grid leaves are fill values, and
                # have to be left out: with them every sum is NaN.
                # Origin: review pass 1, T1
                nrow = np.ma.count(d["grid"][:])
                assert np.all(np.isfinite(value[:nrow]))
                assert np.all(np.isnan(value[nrow:]))
                scale = np.abs(value[:nrow]).sum(axis=0)
                value = value[:nrow].sum(axis=0)
            else:
                scale = snapshot_scale(key, value, sigma)
        snapshot(key, value, tol=tol, scale=scale)
    for name, g in d.groups.items():
        snapshot_group(snapshot, g, tol, prefix + "/" + name, sigma)


def describe_file(d):
    lines = []

    def walk(g, path):
        for name, var in sorted(g.variables.items()):
            lines.append("%s/%s %s %s units=%s" % (
                path, name, var.dtype, var.shape, getattr(var, "units", "")))
        for name, c in sorted(g.groups.items()):
            walk(c, path + "/" + name)
    walk(d, "")
    lines += ["dimension %s %d" % (k, len(v)) for k, v in
              sorted(d.dimensions.items())]
    return "\n".join(lines) + "\n"


# Origin: plan FT9 step 5. What the executor's retrieval writes for its one
# step: the Observation, the Initial state and the first iteration, each with
# solver, state vector, atmosphere and spectra (the output classes of
# python/refractor/framework/output/). Values assumed right as of today.
def test_retrieval_output_file_contents(retrieval_run, snapshot):
    stdout, out = retrieval_run
    d = Dataset(str(out))
    snapshot("structure", describe_file(d))
    snapshot_group(snapshot, d, tol=1e-6)
    r = d["Retrieval/Step_1"]
    assert r["number_iterations"][...] == 1
    assert d["Retrieval"]["number_steps"][...] == 1
    # the stored costs are the ones the solver logged
    costs = [float(x) for x in re.findall(r"Cost function value: (\S+)",
                                          stdout)]
    assert r["Initial/Solver/cost_function"][...] == pytest.approx(
        costs[0], rel=1e-4)
    assert r["Iteration_1/Solver/cost_function"][...] == pytest.approx(
        costs[-1], rel=1e-4)
    # the state vector at the iteration is what the solver accepted
    assert not np.allclose(r["Initial/StateVector/values"][:],
                           r["Iteration_1/StateVector/values"][:])
    d.close()


# Origin: plan FT9 step 5. The simulation: the executor runs only the forward
# model, set to the initial guess, and the output classes make their
# Simulation groups (the configuration has a solver, which a simulation
# doesn't use: see test_simulation_spectra_are_written_under_simulation).
@pytest.fixture(scope="module")
def simulation_run(tmp_path_factory):
    tmp_path = tmp_path_factory.mktemp("simulation_run")
    cfg = tmp_path / "small_simulation_config.py"
    cfg.write_text(config_file % {"example": example_config_file})
    e = StrategyExecutor(str(cfg), output_filename=str(tmp_path / "sim.nc"))
    e.execute_simulation()
    assert not e.output.isopen()
    return tmp_path / "sim.nc"


# Origin: plan FT9 step 5
def test_simulation_output_file_contents(simulation_run, snapshot):
    d = Dataset(str(simulation_run))
    assert d.groups.keys() >= {"Observation", "Simulation"}
    snapshot("structure", describe_file(d))
    snapshot_group(snapshot, d["Simulation"], tol=1e-8, prefix="Simulation")
    d.close()


# Origin: plan FT9 step 5. F0 step 9, bug 171: ConfigurationCreator.attach_output
# (executor/configuration_interface.py:190) gave the spectrum output the
# solver whatever `simulation` was, and ForwardModelRadianceOutput names its
# group "Retrieval/..." when it has a solver (output/radiance.py:39-45), so a
# simulation of a configuration that has a solver wrote its atmosphere and
# state vector under Simulation/Step_1 and its spectra under
# Retrieval/Step_1/Initial/Spectrum, in a file with no Retrieval/number_steps.
def test_simulation_spectra_are_written_under_simulation(simulation_run):
    d = Dataset(str(simulation_run))
    names = group_names(d)
    assert "Simulation/Step_1/Spectrum/Channel_1/Convolved" in names
    assert "Retrieval" not in d.groups
    conv = d["Simulation/Step_1/Spectrum/Channel_1/Convolved"]
    assert conv["radiance"].shape == (24,)
    assert np.all(np.isfinite(conv["radiance"][:]))
    d.close()
