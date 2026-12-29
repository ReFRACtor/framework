#include "solver_finished_fixture.h"
#include "connor_convergence.h"
#include "connor_cost_function.h"
#include "ifstream_cs.h"

using namespace FullPhysics;

SolverFinishedFixture::SolverFinishedFixture()
{
  // The parameters the retrieval in connor_converged was run with
  solver = boost::make_shared<ConnorSolver>(
      boost::make_shared<ConnorCostFunction>(
          config_state_vector, config_forward_model, config_observation),
      boost::make_shared<ConnorConvergence>(config_forward_model, 2.0, 7, 2,
                                            1.4),
      10.0);
  IfstreamCs in(test_data_dir() + "in/solver/connor_converged");
  in >> *solver;
  config_state_vector->update_state(solver->x_solution(),
                                    solver->aposteriori_covariance());
  initial_sv.reference(config_initial_guess);
  apriori_sv.reference(config_a_priori);
  apriori_cov.reference(config_covariance);

  error_analysis.reset(new ConnorErrorAnalysis(solver, config_forward_model,
                                               config_observation));
}
