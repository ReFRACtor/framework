import refractor.framework as rf

from ..factory import param
from ..factory.creator.base import Creator


class LegacyConnorSolver(Creator):

    l1b = param.InstanceOf(rf.Level1b)
    instrument = param.InstanceOf(rf.Instrument)
    forward_model = param.InstanceOf(rf.ForwardModel)

    state_vector = param.InstanceOf(rf.StateVector)

    initial_guess = param.Array(dims=1)
    a_priori = param.Array(dims=1)
    covariance = param.Array(dims=2)

    max_iteration = param.Scalar(int)
    max_divergence = param.Scalar(int)
    max_chisq = param.Scalar(float)
    threshold = param.Scalar(float)
    gamma_initial = param.Scalar(float)

    def create(self, **kwargs):
        sv = self.state_vector()
        fm = self.forward_model()

        observation = rf.ObservationLevel1b(self.l1b(), self.instrument(), fm.spectral_grid)

        cost_func = rf.ConnorCostFunction(sv, fm, observation)
        conv = rf.ConnorConvergence(fm,
                                 self.threshold(),
                                 self.max_iteration(),
                                 self.max_divergence(),
                                 self.max_chisq())

        # Create wrapper function to make the ConnorSolver interface match that of IterativeSolver
        # for at least the solve routine
        def create_solve_wrapper(conn_solver, conn_creator):
            orig_solve_func = conn_solver.solve

            arg_names = ("initial_guess", "a_priori", "covariance")

            def solve_wrapper(*args, **kwargs):
                "Automatically pass initial guess, apriori and covariance to solve routine if no arguments supplied"

                if len(args) == 0 and len(kwargs) == 0:
                    return orig_solve_func(conn_creator.initial_guess(), conn_creator.a_priori(), conn_creator.covariance())

                # The C++ solve takes the three by position, in this order
                if len(args) + len(kwargs) != 3 or set(kwargs) != set(arg_names[len(args):]):
                    raise TypeError("Wrong number of arguments to ConnorSolver::solve. Expected 0 or 3 arguments (initial_guess, a_priori, covariance).")
                return orig_solve_func(*args, *(kwargs[n] for n in arg_names[len(args):]))

            return solve_wrapper

        solver = rf.ConnorSolver(cost_func, conv, self.gamma_initial())
        solver.solve = create_solve_wrapper(solver, self)

        # Use add_observer_and_keep_reference to keep observer from going away as soon
        # as this function ends, since observers are normally kept by a weak reference
        iter_log = rf.ConnorIterationLog(sv)
        solver.add_observer_and_keep_reference(iter_log)

        return solver


__all__ = ["LegacyConnorSolver"]
