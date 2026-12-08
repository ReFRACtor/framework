# End to end: a whole retrieval driven from Python through the executor,
# the way bin/run_rf_config.py does (plan FT5, DR7).
import re
import subprocess
import sys

from netCDF4 import Dataset

from test_support import *
from test_support.creator_support import example_config
from refractor.framework import StrategyExecutor
from refractor.framework.executor.configuration_interface import \
    ConfigurationCreator

run_rf_config_py = os.path.join(os.path.dirname(__file__),
                                "../../bin/run_rf_config.py")

# A configuration file of the kind run_rf_config takes: the lambertian
# example with a small spectral window (24 samples of the A band, a high
# resolution spacing of 0.05 cm^-1) so that the retrieval takes about half a
# minute in a Debug build instead of hours, and the Connor
# solver on the MAP problem (the example's solver, LegacyConnorSolver,
# makes a ConnorSolver that is not an IterativeSolver, which the
# executor's ConfigurationCreator does not capture: see
# test_example_configuration_solver_is_captured).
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
from refractor.framework import load_config_module, find_config_function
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


# Origin: plan FT5 (DR7). There is no pytest marker for long tests in the
# repository (no conftest.py, and pytest.ini defines no markers): this
# test takes about 30 seconds in a Debug build.
# Changed 2026-12-08: the configuration (above) was three windows of 31
# samples, outside the wavenumbers of the reduced ABSCO tables, so the test
# passed only with the full tables; it is one window of 24 samples now.
# It runs the program in its own interpreter: the costs are read from its
# log, and a test run before it in the same process can change where the
# logger writes (a logger turned on, logging configured).
def test_run_rf_config_retrieval_lowers_the_cost(tmp_path):
    cfg = tmp_path / "small_retrieval_config.py"
    cfg.write_text(config_file % {"example": os.path.realpath(os.path.join(
        os.path.dirname(__file__),
        "../../test/unit/config/lambertian_example_config.py"))})
    out = tmp_path / "retrieval_output.nc"
    r = subprocess.run([sys.executable, run_rf_config_py, str(cfg),
                        "-o", str(out)], capture_output=True, text=True,
                       timeout=900, cwd=tmp_path)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    stdout = r.stdout + r.stderr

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


# Origin: plan FT5 (DR7). bug 55: the example configurations cannot
# be run by the executor as they are. ConfigurationCreator captures the
# solver with ObjectCapture(IterativeSolver), but LegacyConnorSolver
# (their solver) makes a ConnorSolver, which is not an IterativeSolver, so
# config.solver is None and StrategyExecutor.run_solver raises "Solver
# object was not defined in configuration".
@pytest.mark.xfail(strict=True,
                   reason="bug 55: the solver of the example "
                   "configurations is not captured by ConfigurationCreator")
def test_example_configuration_solver_is_captured():
    c = ConfigurationCreator(config_dict=example_config("lambertian"))
    assert c.solver is not None
    assert c.state_vector is not None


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
