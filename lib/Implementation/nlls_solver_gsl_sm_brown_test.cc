#include "brown_nlls_problem.h"
#include "unit_test_support.h"
#include "fp_exception.h"
#include "nlls_solver_gsl_sm.h"
#include "function_problem_test_double.h"
#include "fe_disable_exception.h"
#include <cstdio>
#include <fstream>
#include <sstream>
#include <unistd.h>

using namespace FullPhysics;
using namespace blitz;

namespace {
// Runs F with stdout (what the GSL solvers' verbose mode prints with
// printf) going to a file and returns what it wrote.
template<class F> std::string capture_stdout(F f)
{
  std::fflush(stdout);
  char name[] = "/tmp/refractor_capture_XXXXXX";
  int fd = mkstemp(name);
  int saved = dup(1);
  dup2(fd, 1);
  f();
  std::fflush(stdout);
  dup2(saved, 1);
  close(saved);
  close(fd);
  std::ifstream in(name);
  std::stringstream ss;
  ss << in.rdbuf();
  std::remove(name);
  return ss.str();
}
}

BOOST_FIXTURE_TEST_SUITE(nlls_solver_gsl_sm_brown, GlobalFixture)

/* convergence check thresholds */
double x_tol = 1.0e-6, g_tol = 6.0555e-06, f_tol = 1.0e-6;
bool verbose = false;

BOOST_AUTO_TEST_CASE(brown_gsl_sm__default)
{
  //  Create the problem
  //
  Array<double, 1> x0(2);
  x0 = 1.0, 1.0;
  boost::shared_ptr<BrownNLLSProblem> nlls(new BrownNLLSProblem);

  //  Set the problem at the initial guess.
  //
  nlls->parameters(x0);

  //  Create the solver with almost all default setting,
  //  and solve the NLLS problem.
  //
  NLLSSolverGSLSM solver(nlls, 100);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSLSM::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

  // std::cout
  //    << "Testing NLLSSolverGSLSM with Brown function:" << std::endl
  //    << "   Number of residual function evaluations = " << n_f_calls << std::endl
  //    << "   Number of jacobian function evaluations = " << n_j_calls << std::endl
  //    << "   Final solver status = " << solver.status_str() << std::endl
  //    << "   Final problem status (point) = " << nlls->parameters() << std::endl
  //    << "   Final problem status (cost value) = " << cst << std::endl
  //    << "   Final problem status (gradient) = " << nlls->gradient() << std::endl;
  // for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //    std::cout
  //       << "   ========================================" << std::endl
  //       << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //       << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //       << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

  BOOST_CHECK_EQUAL(static_cast<int>(solver.accepted_points().size()),
                    solver.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.cost_at_accepted_points().size()),
                    solver.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(
      static_cast<int>(solver.gradient_at_accepted_points().size()),
      solver.num_accepted_steps() + 1);

  std::size_t iLast = static_cast<std::size_t>(solver.num_accepted_steps());
  BOOST_CHECK_EQUAL(cst, solver.cost_at_accepted_points()[iLast]);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->parameters() - solver.accepted_points()[iLast])), 0.0,
      1e-12);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->gradient() - solver.gradient_at_accepted_points()[iLast])),
      0.0, 1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSLSM::SUCCESS));
  BOOST_CHECK(n_f_calls < 25);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001));
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.0e6, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(1), 2.0e-6, 0.01);
}

BOOST_AUTO_TEST_CASE(brown_gsl_sm__lm_more_svd)
{
  //  Create the problem
  //
  Array<double, 1> x0(2);
  x0 = 1.0, 1.0;
  boost::shared_ptr<BrownNLLSProblem> nlls(new BrownNLLSProblem);

  //  Set the problem at the initial guess.
  //
  nlls->parameters(x0);

  //  Create the solver and solve the NLLS problem.
  //  Solver is set to the Lev/Mar trust region method
  //  with More's scaling, and it will use SVD for solving
  //  linear systems.
  //
  gsl_multifit_nlinear_parameters fdf_params =
      gsl_multifit_nlinear_default_parameters();
  fdf_params.trs = gsl_multifit_nlinear_trs_lm;
  fdf_params.scale = gsl_multifit_nlinear_scale_more;
  fdf_params.solver = gsl_multifit_nlinear_solver_svd;
  //
  NLLSSolverGSLSM solver(nlls, 100, fdf_params);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSLSM::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

  // std::cout
  //    << "Testing NLLSSolverGSLSM with Brown function:" << std::endl
  //    << "   Number of residual function evaluations = " << n_f_calls << std::endl
  //    << "   Number of jacobian function evaluations = " << n_j_calls << std::endl
  //    << "   Final solver status = " << solver.status_str() << std::endl
  //    << "   Final problem status (point) = " << nlls->parameters() << std::endl
  //    << "   Final problem status (cost value) = " << cst << std::endl
  //    << "   Final problem status (gradient) = " << nlls->gradient() << std::endl;
  // for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //    std::cout
  //       << "   ========================================" << std::endl
  //       << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //       << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //       << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

  BOOST_CHECK_EQUAL(static_cast<int>(solver.accepted_points().size()),
                    solver.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.cost_at_accepted_points().size()),
                    solver.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(
      static_cast<int>(solver.gradient_at_accepted_points().size()),
      solver.num_accepted_steps() + 1);

  std::size_t iLast = static_cast<std::size_t>(solver.num_accepted_steps());
  BOOST_CHECK_EQUAL(cst, solver.cost_at_accepted_points()[iLast]);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->parameters() - solver.accepted_points()[iLast])), 0.0,
      1e-12);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->gradient() - solver.gradient_at_accepted_points()[iLast])),
      0.0, 1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSLSM::SUCCESS));
  BOOST_CHECK(n_f_calls < 25);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001));
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.0e6, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(1), 2.0e-6, 0.01);
}

BOOST_AUTO_TEST_CASE(brown_gsl_sm__lmaccel_more_svd)
{
  //  Create the problem
  //
  Array<double, 1> x0(2);
  x0 = 1.0, 1.0;
  boost::shared_ptr<BrownNLLSProblem> nlls(new BrownNLLSProblem);

  //  Set the problem at the initial guess.
  //
  nlls->parameters(x0);

  //  Create the solver and solve the NLLS problem.  Solver
  //  is set to the Lev/Mar accelerated trust region method
  //  with More's scaling, and it will use SVD for solving
  //  linear systems.
  //
  gsl_multifit_nlinear_parameters fdf_params =
      gsl_multifit_nlinear_default_parameters();
  fdf_params.trs = gsl_multifit_nlinear_trs_lmaccel;
  fdf_params.scale = gsl_multifit_nlinear_scale_more;
  fdf_params.solver = gsl_multifit_nlinear_solver_svd;
  fdf_params.fdtype = GSL_MULTIFIT_NLINEAR_CTRDIFF;
  //
  NLLSSolverGSLSM solver(nlls, 100, fdf_params);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSLSM::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

  // std::cout
  //    << "Testing NLLSSolverGSLSM with Brown function:" << std::endl
  //    << "   Number of residual function evaluations = " << n_f_calls << std::endl
  //    << "   Number of jacobian function evaluations = " << n_j_calls << std::endl
  //    << "   Final solver status = " << solver.status_str() << std::endl
  //    << "   Final problem status (point) = " << nlls->parameters() << std::endl
  //    << "   Final problem status (cost value) = " << cst << std::endl
  //    << "   Final problem status (gradient) = " << nlls->gradient() << std::endl;
  // for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //    std::cout
  //       << "   ========================================" << std::endl
  //       << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //       << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //       << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

  BOOST_CHECK_EQUAL(static_cast<int>(solver.accepted_points().size()),
                    solver.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.cost_at_accepted_points().size()),
                    solver.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(
      static_cast<int>(solver.gradient_at_accepted_points().size()),
      solver.num_accepted_steps() + 1);

  std::size_t iLast = static_cast<std::size_t>(solver.num_accepted_steps());
  BOOST_CHECK_EQUAL(cst, solver.cost_at_accepted_points()[iLast]);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->parameters() - solver.accepted_points()[iLast])), 0.0,
      1e-12);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->gradient() - solver.gradient_at_accepted_points()[iLast])),
      0.0, 1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSLSM::SUCCESS));
  BOOST_CHECK(n_f_calls < 50);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001));
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.0e6, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(1), 2.0e-6, 0.01);
}

BOOST_AUTO_TEST_CASE(brown_gsl_sm__subspace2D_more_svd)
{
  //  Create the problem
  //
  Array<double, 1> x0(2);
  x0 = 1.0, 1.0;
  boost::shared_ptr<BrownNLLSProblem> nlls(new BrownNLLSProblem);

  //  Set the problem at the initial guess.
  //
  nlls->parameters(x0);

  //  Create the solver and solve the NLLS problem.
  //  Solver is set to the Subspace2D trust region method
  //  with More's scaling, and it will use SVD for solving
  //  linear systems.
  //
  gsl_multifit_nlinear_parameters fdf_params =
      gsl_multifit_nlinear_default_parameters();
  fdf_params.trs = gsl_multifit_nlinear_trs_subspace2D;
  fdf_params.scale = gsl_multifit_nlinear_scale_more;
  fdf_params.solver = gsl_multifit_nlinear_solver_svd;
  //
  NLLSSolverGSLSM solver(nlls, 100, fdf_params);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSLSM::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

  // std::cout
  //    << "Testing NLLSSolverGSLSM with Brown function:" << std::endl
  //    << "   Number of residual function evaluations = " << n_f_calls << std::endl
  //    << "   Number of jacobian function evaluations = " << n_j_calls << std::endl
  //    << "   Final solver status = " << solver.status_str() << std::endl
  //    << "   Final problem status (point) = " << nlls->parameters() << std::endl
  //    << "   Final problem status (cost value) = " << cst << std::endl
  //    << "   Final problem status (gradient) = " << nlls->gradient() << std::endl;
  // for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //    std::cout
  //       << "   ========================================" << std::endl
  //       << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //       << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //       << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

  BOOST_CHECK_EQUAL(static_cast<int>(solver.accepted_points().size()),
                    solver.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.cost_at_accepted_points().size()),
                    solver.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(
      static_cast<int>(solver.gradient_at_accepted_points().size()),
      solver.num_accepted_steps() + 1);

  std::size_t iLast = static_cast<std::size_t>(solver.num_accepted_steps());
  BOOST_CHECK_EQUAL(cst, solver.cost_at_accepted_points()[iLast]);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->parameters() - solver.accepted_points()[iLast])), 0.0,
      1e-12);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->gradient() - solver.gradient_at_accepted_points()[iLast])),
      0.0, 1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSLSM::SUCCESS));
  BOOST_CHECK(n_f_calls < 20);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001));
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.0e6, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(1), 2.0e-6, 0.01);
}

BOOST_AUTO_TEST_CASE(brown_gsl_sm__ddogleg_more_svd)
{
  //  Create the problem
  //
  Array<double, 1> x0(2);
  x0 = 1.0, 1.0;
  boost::shared_ptr<BrownNLLSProblem> nlls(new BrownNLLSProblem);

  //  Set the problem at the initial guess.
  //
  nlls->parameters(x0);

  //  Create the solver and solve the NLLS problem.
  //  Solver is set to the DDogLeg trust region method
  //  with More's scaling, and it will use SVD for solving
  //  linear systems.
  //
  gsl_multifit_nlinear_parameters fdf_params =
      gsl_multifit_nlinear_default_parameters();
  fdf_params.trs = gsl_multifit_nlinear_trs_ddogleg;
  fdf_params.scale = gsl_multifit_nlinear_scale_more;
  fdf_params.solver = gsl_multifit_nlinear_solver_svd;
  //
  NLLSSolverGSLSM solver(nlls, 100, fdf_params);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSLSM::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

  // std::cout
  //    << "Testing NLLSSolverGSLSM with Brown function:" << std::endl
  //    << "   Number of residual function evaluations = " << n_f_calls << std::endl
  //    << "   Number of jacobian function evaluations = " << n_j_calls << std::endl
  //    << "   Final solver status = " << solver.status_str() << std::endl
  //    << "   Final problem status (point) = " << nlls->parameters() << std::endl
  //    << "   Final problem status (cost value) = " << cst << std::endl
  //    << "   Final problem status (gradient) = " << nlls->gradient() << std::endl;
  // for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //    std::cout
  //       << "   ========================================" << std::endl
  //       << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //       << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //       << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

  BOOST_CHECK_EQUAL(static_cast<int>(solver.accepted_points().size()),
                    solver.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.cost_at_accepted_points().size()),
                    solver.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(
      static_cast<int>(solver.gradient_at_accepted_points().size()),
      solver.num_accepted_steps() + 1);

  std::size_t iLast = static_cast<std::size_t>(solver.num_accepted_steps());
  BOOST_CHECK_EQUAL(cst, solver.cost_at_accepted_points()[iLast]);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->parameters() - solver.accepted_points()[iLast])), 0.0,
      1e-12);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->gradient() - solver.gradient_at_accepted_points()[iLast])),
      0.0, 1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSLSM::SUCCESS));
  BOOST_CHECK(n_f_calls < 20);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001));
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.0e6, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(1), 2.0e-6, 0.01);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(print)
{
  BrownNLLSProblem nlls;
  BOOST_CHECK_EQUAL(nlls.print_to_string(), "BrownNLLSProblem");
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(verbose_print_state)
{
  Array<double, 1> x0(2);
  x0 = 1.0, 1.0;
  boost::shared_ptr<BrownNLLSProblem> nlls(new BrownNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSLSM solver(nlls, 100, gsl_multifit_nlinear_default_parameters(),
                         1.0e-6, 6.0555e-06, 0.0, true);
  std::string out = capture_stdout([&]() { solver.solve(); });
  BOOST_CHECK(
      out.contains("Solver 'trust-region/levenberg-marquardt';  iter ="));
  BOOST_CHECK(out.contains("Where x is"));
}

// The residual is a NaN at the point the first step tries. The solver accepted it and said SUCCESS.
// Origin: review pass 1, VI-1
BOOST_AUTO_TEST_CASE(nan_at_trial_point)
{
  FeDisableException disable_fp;
  boost::shared_ptr<FunctionProblem> p = nan_at_trial();
  NLLSSolverGSLSM solver(p, 100);
  solver.solve();
  BOOST_CHECK_EQUAL(solver.status_str(), std::string("SUCCESS"));
  BOOST_CHECK_SMALL(p->parameters()(0) - std::exp(-3.0), 1e-5);
  BOOST_CHECK_SMALL(p->parameters()(1) - 2, 1e-5);
  BOOST_CHECK_LT(p->num_cost_evaluations(), 40);
  for(double c : solver.cost_at_accepted_points())
    BOOST_CHECK(std::isfinite(c));
}

// No step from the start makes the cost smaller: that isn't a success, and
// the problem stays at the start.
// Origin: review pass 1, I19
BOOST_AUTO_TEST_CASE(no_step_accepted)
{
  boost::shared_ptr<FunctionProblem> p = wrong_jacobian();
  NLLSSolverGSLSM solver(p, 100);
  solver.solve();
  BOOST_CHECK_EQUAL(solver.status_str(), std::string("STALLED"));
  BOOST_CHECK_EQUAL(p->parameters()(0), 0.0);
  BOOST_CHECK_EQUAL(solver.cost_at_accepted_points().back(), 0.5);
}

// A start at the solution is a success, though no step can improve it
// Origin: review pass 1, I19
BOOST_AUTO_TEST_CASE(start_at_solution)
{
  boost::shared_ptr<FunctionProblem> p = nan_at_trial();
  Array<double, 1> x0(2);
  x0 = std::exp(-3.0), 2;
  p->parameters(x0);
  NLLSSolverGSLSM solver(p, 100);
  solver.solve();
  BOOST_CHECK_EQUAL(solver.status_str(), std::string("SUCCESS"));
}

// A model that is a NaN at the start
// Origin: review pass 1, VI-1
BOOST_AUTO_TEST_CASE(nan_at_start)
{
  FeDisableException disable_fp;
  boost::shared_ptr<FunctionProblem> p = nan_at_trial();
  Array<double, 1> x0(2);
  x0 = -1, 0;
  p->parameters(x0);
  NLLSSolverGSLSM solver(p, 100);
  solver.solve();
  BOOST_CHECK_EQUAL(solver.status_str(), std::string("ERROR"));
}

// Fewer residuals than parameters: GSL's error handler ended the process
// Origin: review pass 1, I12
BOOST_AUTO_TEST_CASE(fewer_residuals_than_parameters)
{
  boost::shared_ptr<FunctionProblem> p = nan_at_trial();
  p->nres = 1;
  NLLSSolverGSLSM solver(p, 100);
  CHECK_THROW_EXCEPTION_CONTAINS(
      solver.solve(), "The problem has 1 residuals and 2 parameters");
}

// A Jacobian that is a NaN at a point the solver accepted
// Origin: review pass 1, VI-1
BOOST_AUTO_TEST_CASE(nan_jacobian)
{
  FeDisableException disable_fp;
  boost::shared_ptr<FunctionProblem> p = nan_at_trial();
  p->df = [](const Array<double, 1>& x) {
    Array<double, 2> j(2, 2);
    j = 1 / x(0), 0, 0,
    (x(1) == 0 ? 1 : std::numeric_limits<double>::quiet_NaN());
    return j;
  };
  NLLSSolverGSLSM solver(p, 100);
  solver.solve();
  BOOST_CHECK_EQUAL(solver.status_str(), std::string("ERROR"));
}

BOOST_AUTO_TEST_SUITE_END()
