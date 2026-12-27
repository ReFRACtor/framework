# Tests of the netCDF output classes of refractor.framework.heritage.output, driven
# directly with small stand-in objects (the end-to-end retrieval's output
# file is checked in heritage_strategy_executor_test.py). Plan FT9 step 5.
import pytest

pytest.importorskip("netCDF4")

from types import SimpleNamespace as NS

import numpy as np
import pytest
from netCDF4 import Dataset, chartostring

from test_support import *
from refractor.framework.heritage.output.base import OutputBase
from refractor.framework.heritage.output.atmosphere import (AtmosphereOutputSimulation,
                                                    AtmosphereOutputRetrieval)
from refractor.framework.heritage.output.radiance import (ForwardModelRadianceOutput,
                                                  ObservationRadianceOutput)
from refractor.framework.heritage.output.solver import SolverIterationOutput
from refractor.framework.heritage.output.state_vector import (
    StateVectorOutputRetrieval, StateVectorOutputSimulation)


@pytest.fixture
def nc(tmp_path):
    d = Dataset(str(tmp_path / "out.nc"), "w")
    yield d
    d.close()


def text(var):
    return [str(s).strip() for s in chartostring(var[:])]


# Origin: plan FT9 step 5
def test_group_names():
    o = OutputBase(None)
    assert o.base_group_name() == "Simulation/"
    assert o.base_group_name(0) == "Retrieval/"
    assert o.base_group_name(None, "pre") == "pre/Simulation/"
    assert o.base_group_name(2, "pre/") == "pre/Retrieval/"
    assert o.step_group_name() == "Simulation/"
    assert o.step_group_name(0) == "Simulation/Step_1/"
    assert o.step_group_name(2, 1, "p") == "p/Retrieval/Step_3/"
    assert o.iter_step_group_name(1) == "Simulation/Step_2/"
    assert o.iter_step_group_name(0, 0) == "Retrieval/Step_1/Initial/"
    assert o.iter_step_group_name(0, 4) == "Retrieval/Step_1/Iteration_4/"
    assert o.iter_step_group_name(None, 3) == "Retrieval/Iteration_3/"


# Origin: plan FT9 step 5
def test_base_create_helpers(nc):
    o = OutputBase(nc)
    assert o.create_dimension("n", 4) == "n"
    assert o.create_dimension("n", 9) == "n"
    assert len(nc.dimensions["n"]) == 4
    assert o.create_dimension("m", 2, step_index=3) == "m_s3"
    assert o.create_dimension("u") == "u"
    assert nc.dimensions["u"].isunlimited()
    g = o.create_group("g")
    assert nc.groups["g"] is g
    sub = o.create_group("s", g)
    assert "s" in g.groups
    v = o.create_variable("v", sub, float, ("n",))
    assert o.create_variable("v", sub, float, ("n",)) is v
    s = o.set_string_variable("names", g, ("m_s3", "u"), ["a", "bcd"])
    assert text(s) == ["a", "bcd"]
    assert o.set_string_variable("names", g, ("m_s3", "u"), ["xyz", "w"]) is s
    assert text(s) == ["xyz", "w"]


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


# Origin: plan FT9 step 5. The solver's output per accepted iteration:
# the first (Initial) has no gradient, the second one has.
def test_solver_iteration_output(nc):
    solver = FakeSolver()
    out = SolverIterationOutput(nc, solver, 0)
    out.notify_update(None)
    solver.num_accepted_steps = 1
    out.notify_update(None)
    assert nc["Retrieval"]["number_steps"][...] == 1
    assert nc["Retrieval/Step_1"]["number_iterations"][...] == 1
    ini = nc["Retrieval/Step_1/Initial/Solver"]
    it1 = nc["Retrieval/Step_1/Iteration_1/Solver"]
    assert ini["cost_function"][...] == 12.5
    assert it1["cost_function"][...] == 3.25
    assert str(chartostring(ini["status"][:])) == "SUCCESS"
    assert ini["iteration_index"][...] == 0
    assert it1["iteration_index"][...] == 1
    np.testing.assert_array_equal(it1["covariance_a_posteriori"][:],
                                  [[1.0, 0.5], [0.5, 2.0]])
    np.testing.assert_array_equal(it1["gradient"][:], [0.5, -1.5])
    assert "gradient" not in ini.variables


# Origin: plan FT9 step 5. A solver that is not a MAP problem and has no
# gradients gets only the cost, status and iteration.
def test_solver_iteration_output_plain_solver(nc):
    out = SolverIterationOutput(nc, FakeSolver(False, False), 2)
    out.notify_update(None)
    g = nc["Retrieval/Step_3/Initial/Solver"]
    assert set(g.variables) == {"cost_function", "status", "iteration_index"}
    assert nc["Retrieval"]["number_steps"][...] == 3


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


class FakeStateVector:
    state = np.array([1.0, 2.0, 3.0])
    state_covariance = np.diag([4.0, 5.0, 6.0])
    state_vector_name = ["alpha", "b", "gamma_long"]


# Origin: plan FT9 step 5
def test_state_vector_output_simulation_and_retrieval(nc):
    StateVectorOutputSimulation(nc, 0, FakeStateVector())
    g = nc["Simulation/Step_1/StateVector"]
    assert text(g["names"]) == ["alpha", "b", "gamma_long"]
    np.testing.assert_array_equal(g["values"][:], [1.0, 2.0, 3.0])
    np.testing.assert_array_equal(g["covariance_a_priori"][:],
                                  np.diag([4.0, 5.0, 6.0]))
    sv = FakeStateVector()
    out = StateVectorOutputRetrieval(nc, 1, sv)
    out.notify_update(FakeSolver())
    # a second notification for the iteration overwrites in place
    sv.state = np.array([7.0, 8.0, 9.0])
    out.notify_update(FakeSolver())
    g = nc["Retrieval/Step_2/Initial/StateVector"]
    np.testing.assert_array_equal(g["values"][:], [7.0, 8.0, 9.0])
    assert "state_vector_s2" in nc.dimensions


def fake_atmosphere(aerosol):
    pressure = NS(pressure_grid=lambda: NS(
        value=NS(value=np.array([100.0, 500.0, 1000.0])),
        units=NS(name="Pa")))
    temperature = NS(temperature_grid=lambda p: NS(
        value=NS(value=np.array([210.0, 250.0, 290.0])), units=NS(name="K")))
    vmrs = {"O2": np.array([0.2, 0.2, 0.2]), "CO2": np.array([4e-4, 4e-4, 4e-4])}
    absorber = NS(
        number_species=2,
        gas_name=lambda i: ["O2", "CO2"][i],
        absorber_vmr=lambda n: NS(vmr_grid=lambda p: NS(value=vmrs[n])),
        gas_number_density_layer=lambda s: NS(
            value=NS(value=np.array([[1.0, 2.0], [3.0, 4.0]])),
            units=NS(name="m^-2")),
        total_air_number_density_layer=lambda s: NS(
            value=NS(value=np.array([10.0, 20.0])), units=NS(name="m^-2")))
    return NS(number_layer=2, pressure=pressure, temperature=temperature,
              absorber=absorber, aerosol=aerosol)


def fake_aerosol(n):
    return NS(number_particle=n, aerosol_name=["dust", "ice"][:n],
              aerosol_extinction=lambda i: NS(aerosol_extinction=lambda: NS(
                  value=np.array([0.1, 0.2, 0.3]) * (i + 1))))


# Origin: plan FT9 step 5. Dimensions get the 0-based step index in their
# names here (num_layer_s0 for step 1) and the 1-based one in the state
# vector and solver output: that is today's naming.
def test_atmosphere_output_simulation_with_aerosol(nc):
    AtmosphereOutputSimulation(nc, 0, fake_atmosphere(fake_aerosol(2)))
    g = nc["Simulation/Step_1/Atmosphere"]
    np.testing.assert_array_equal(g["pressure_levels"][:], [100, 500, 1000])
    assert g["pressure_levels"].units == "Pa"
    np.testing.assert_array_equal(g["temperature_levels"][:], [210, 250, 290])
    assert g["temperature_levels"].units == "K"
    a = g["Absorber"]
    assert text(a["gas_names"]) == ["O2", "CO2"]
    np.testing.assert_array_equal(a["vmr"][:], [[0.2] * 3, [4e-4] * 3])
    np.testing.assert_array_equal(a["gas_number_density_layer"][:],
                                  [[1.0, 3.0], [2.0, 4.0]])
    assert a["gas_number_density_layer"].units == "m^-2"
    np.testing.assert_array_equal(a["total_dry_air_number_density_layer"][:],
                                  [10.0, 20.0])
    ae = g["Aerosol"]
    assert text(ae["aerosol_names"]) == ["dust", "ice"]
    np.testing.assert_allclose(ae["extinction"][:], [[0.1, 0.2, 0.3],
                                                     [0.2, 0.4, 0.6]])
    assert len(nc.dimensions["num_layer_s0"]) == 2
    assert len(nc.dimensions["num_level_s0"]) == 3


# Origin: plan FT9 step 5: no aerosol, or none present, gives no Aerosol group
@pytest.mark.parametrize("aerosol", [None, "empty"])
def test_atmosphere_output_without_aerosol(nc, aerosol):
    if aerosol == "empty":
        aerosol = fake_aerosol(0)
    AtmosphereOutputSimulation(nc, 1, fake_atmosphere(aerosol))
    g = nc["Simulation/Step_2/Atmosphere"]
    assert "Aerosol" not in g.groups
    assert "Absorber" in g.groups
    assert "num_layer_s1" in nc.dimensions


# Origin: plan FT9 step 5. The retrieval version writes at each iteration,
# on the Initial group and then the Iteration_n ones; an exception is raised
# on again after its traceback is printed.
def test_atmosphere_output_retrieval(nc):
    out = AtmosphereOutputRetrieval(nc, 0, fake_atmosphere(None))
    solver = FakeSolver()
    out.notify_update(solver)
    solver.num_accepted_steps = 2
    out.notify_update(solver)
    assert "Atmosphere" in nc["Retrieval/Step_1/Initial"].groups
    assert "Atmosphere" in nc["Retrieval/Step_1/Iteration_2"].groups
    out.atm = None
    with pytest.raises(AttributeError):
        out.notify_update(solver)


def named_spectrum(name, index, n, constant, offset=0.0):
    jac = np.arange(n * 2, dtype=float).reshape(n, 2) + offset
    return NS(name=name, index=index,
              spectral_domain=NS(data=np.linspace(1.0, 2.0, n)),
              spectral_range=NS(
                  data=np.linspace(10.0, 20.0, n) + offset,
                  units=NS(name="W"),
                  data_ad=NS(is_constant=constant, jacobian=jac)))


# Origin: plan FT9 step 5. A forward model's spectra: only the two named
# kinds are kept; with a solver they go to the iteration's group, otherwise
# to the simulation one; a shorter spectrum written over a longer one leaves
# the rest as fill values.
def test_forward_model_radiance_output(nc):
    out = ForwardModelRadianceOutput(nc, 0)
    out.notify_update(named_spectrum("something_else", 0, 3, False))
    assert "Simulation" not in nc.groups
    out.notify_update(named_spectrum("high_res_rt", 0, 5, False))
    out.notify_update(named_spectrum("convolved", 1, 3, True))
    mono = nc["Simulation/Step_1/Spectrum/Channel_1/Monochromatic"]
    np.testing.assert_allclose(mono["grid"][:], np.linspace(1, 2, 5))
    np.testing.assert_allclose(mono["radiance"][:], np.linspace(10, 20, 5))
    assert mono["radiance"].units == "W"
    assert mono["jacobian"].shape == (5, 2)
    conv = nc["Simulation/Step_1/Spectrum/Channel_2/Convolved"]
    assert "jacobian" not in conv.variables
    assert "instrument_grid_s1c2" in nc.dimensions
    # written again over the same group with fewer points
    out.notify_update(named_spectrum("high_res_rt", 0, 3, False, offset=1.0))
    rad = mono["radiance"][:]
    np.testing.assert_allclose(rad[:3], np.linspace(10, 20, 3) + 1.0)
    assert np.all(np.ma.getmaskarray(rad)[3:])
    jac = mono["jacobian"][:]
    np.testing.assert_allclose(jac[:3], np.arange(6).reshape(3, 2) + 1.0)
    assert np.all(np.ma.getmaskarray(jac)[3:])


# Origin: plan FT9 step 5
def test_forward_model_radiance_output_with_solver(nc):
    solver = FakeSolver()
    solver.num_accepted_steps = 1
    out = ForwardModelRadianceOutput(nc, 0, solver)
    out.notify_update(named_spectrum("convolved", 0, 3, False))
    # the solver hasn't counted the iteration being computed yet
    assert "Retrieval/Step_1/Iteration_2/Spectrum/Channel_1/Convolved" in [
        p for p in _all_groups(nc)]


def _all_groups(g, prefix=""):
    for n, c in g.groups.items():
        yield prefix + n
        yield from _all_groups(c, prefix + n + "/")


class FakeL1b:
    def number_spectrometer(self):
        return 2

    def sample_grid(self, i):
        return NS(data=np.array([1.0, 2.0, 3.0]) + i,
                  units=NS(name="micron"))

    def radiance(self, i):
        return NS(data=np.array([4.0, 5.0, 6.0]) * (i + 1),
                  units=NS(name="W"), uncertainty=np.array([.1, .2, .3]))


# Origin: plan FT9 step 5. The observation is written once, when the class is
# made (a second class for another step leaves it), and each iteration gets
# the list of observation samples the forward model used.
def test_observation_radiance_output(nc):
    fm = NS(spectral_grid=NS(pixel_list=lambda i: [[0, 2, 4], []][i]))
    out = ObservationRadianceOutput(nc, 0, FakeL1b(), fm)
    ch = nc["Observation/Channel_2"]
    np.testing.assert_array_equal(ch["grid"][:], [2.0, 3.0, 4.0])
    assert ch["grid"].units == "micron"
    np.testing.assert_array_equal(ch["radiance"][:], [8.0, 10.0, 12.0])
    assert ch["radiance"].units == "W"
    np.testing.assert_allclose(ch["uncertainty"][:], [.1, .2, .3])
    ObservationRadianceOutput(nc, 1, FakeL1b(), fm)
    assert "observation_grid_s2c1" not in nc.dimensions
    solver = FakeSolver()
    out.notify_update(solver)
    solver.num_accepted_steps = 3
    out.notify_update(solver)
    s = nc["Retrieval/Step_1/Iteration_3/Spectrum"]
    np.testing.assert_array_equal(s["Channel_1/observation_sample_indexes"][:],
                                  [0, 2, 4])
    # no samples in a channel, no variable
    assert "observation_sample_indexes" not in s["Channel_2"].variables
    # written again in place
    out.notify_update(solver)
