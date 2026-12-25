# Tests of the netCDF output classes of refractor.framework.output, driven
# directly with small stand-in objects (the end-to-end retrieval's output
# file is checked in executor_retrieval_test.py). Plan FT9 step 5.
from types import SimpleNamespace as NS

import numpy as np
import pytest
from netCDF4 import Dataset, chartostring

from test_support import *
from refractor.framework.output.base import OutputBase
from refractor.framework.output.atmosphere import (AtmosphereOutputSimulation,
                                                    AtmosphereOutputRetrieval)
from refractor.framework.output.radiance import (ForwardModelRadianceOutput,
                                                  ObservationRadianceOutput)
from refractor.framework.output.solver import SolverIterationOutput
from refractor.framework.output.state_vector import (
    StateVectorOutputRetrieval, StateVectorOutputSimulation)


@pytest.fixture
def nc(tmp_path):
    d = Dataset(str(tmp_path / "out.nc"), "w")
    yield d
    d.close()


class FakeSolver:
    def __init__(self, with_problem=True, gradients=True):
        self.num_accepted_steps = 0
        self.cost_at_accepted_points = [12.5, 3.25, 1.5]
        self.status_str = "SUCCESS"
        if with_problem:
            self.problem = NS(max_a_posteriori=NS(
                a_posteriori_covariance=np.array([[1.0, 0.5], [0.5, 2.0]])))
        self.gradients = gradients

    # one gradient for each accepted step: none at the start
    @property
    def gradient_at_accepted_points(self):
        if not self.gradients:
            raise AttributeError("gradient_at_accepted_points")
        return [np.array([0.5, -1.5]),
                np.array([0.25, -0.75])][:self.num_accepted_steps]


# Origin: plan FT9 step 5. F0 step 9, bug 172: SolverIterationOutput looked
# for "num_accepted" in the group's variables but created "iteration_index"
# (output/solver.py:82-85), so a second notification for the same iteration
# (the other variables are all reused) failed creating the variable twice.
# The second one overwrites the first in place.
def test_solver_iteration_output_twice_for_one_iteration(nc):
    solver = FakeSolver()
    out = SolverIterationOutput(nc, solver, 0)
    out.notify_update(None)
    solver.cost_at_accepted_points = [7.0]
    out.notify_update(None)
    g = nc["Retrieval/Step_1/Initial/Solver"]
    assert set(g.variables) == {"cost_function", "status", "iteration_index",
                                "covariance_a_posteriori"}
    assert g["iteration_index"][...] == 0
    assert g["cost_function"][...] == 7.0
