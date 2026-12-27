import refractor.framework as rf


def connor_solver(config):
    '''A ConnorSolver for a configuration fixture (which holds none), with
    the parameters LegacyConnorSolver had in the examples.'''
    fm = config.forward_model
    return rf.ConnorSolver(rf.ConnorCostFunction(config.state_vector, fm, config.observation),
                           rf.ConnorConvergence(fm, 2.0, 7, 2, 1.4), 10.0)
