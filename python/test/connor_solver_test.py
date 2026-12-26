# Bad arguments to ConnorSolver.solve: sizes that don't agree, wrong types and
# ranks. (None, bug 33, is in none_argument_test.py.) Each case raises before
# the forward model runs, so they are quick.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *
from test_support.connor_support import connor_solver

pytestmark = require_serialize


@pytest.fixture(scope="module")
def solver():
    return connor_solver(rf.read_shelve(serialized_test_data_dir + "lambertian_example_config.bin.gz"))


# Origin: plan FT7: initial guess and a priori of different sizes
def test_solve_guess_and_apriori_sizes(solver):
    x = np.ones(20)
    with pytest.raises(RuntimeError, match="Intitial guess and Apriori must be the same size"):
        solver.solve(np.ones(5), x, np.eye(20))
    with pytest.raises(RuntimeError, match="Intitial guess and Apriori must be the same size"):
        solver.solve(x, np.ones(5), np.eye(20))


# Origin: plan FT7: a covariance that isn't square or isn't the size of the a priori
@pytest.mark.parametrize("shape", [(5, 5), (20, 21), (21, 20), (0, 0)])
def test_solve_covariance_size(solver, shape):
    x = np.ones(20)
    with pytest.raises(RuntimeError, match="Apriori and Apriori_cov must be the same size"):
        solver.solve(x, x, np.zeros(shape))


# Origin: plan FT7: everything of size 0, or of a size the state vector
# doesn't have: the state vector says what it expected
def test_solve_empty_arrays(solver):
    with pytest.raises(RuntimeError, match="StateVector is of size: 0 not the expected size"):
        solver.solve(np.zeros(0), np.zeros(0), np.zeros((0, 0)))


# Origin: plan FT7: a rank 2 array for a vector, a string
@pytest.mark.parametrize("guess", [np.zeros((20, 20)), "a"])
def test_solve_wrong_type_or_rank(solver, guess):
    with pytest.raises(TypeError, match="expecting type  Array<double,1>"):
        solver.solve(guess, np.ones(20), np.eye(20))


# Origin: plan FT7: the constructor takes a negative or NaN gamma and a save
# directory that doesn't exist without checking them (nothing is written until
# the solve), but a None convergence object is accepted too (bug 33, used at solve)
def test_constructor_accepts_unchecked_values(solver):
    cf, conv = solver.cost_function, solver.convergence_check
    rf.ConnorSolver(cf, conv, -1.0)
    rf.ConnorSolver(cf, conv, float("nan"))
    rf.ConnorSolver(cf, conv, 0.0, "/nonexistent/dir/x")


# Origin: plan FT7: a wrong type for the cost function or convergence check
def test_constructor_wrong_types(solver):
    with pytest.raises(TypeError):
        rf.ConnorSolver(5, solver.convergence_check)
    with pytest.raises(TypeError):
        rf.ConnorSolver(solver.cost_function, "x")
    with pytest.raises(TypeError):
        rf.ConnorCostFunction(solver.cost_function, solver.cost_function, solver.cost_function)
