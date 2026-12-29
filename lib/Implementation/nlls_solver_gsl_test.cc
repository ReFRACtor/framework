#include "bard_nlls_problem.h"
#include "brown_nlls_problem.h"
#include "freudenstein_roth_nlls_problem.h"
#include "helical_valley_nlls_problem.h"
#include "jennrich_sampson_nlls_problem.h"
#include "meyer_nlls_problem.h"
#include "powell_nlls_problem.h"
#include "powell_singular_nlls_problem.h"
#include "rosenbrock2_nlls_problem.h"
#include "unit_test_support.h"
#include "fp_exception.h"
#include "nlls_solver_gsl.h"
#include "gsl_lsp.h"
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include "snapshot_test_support.h"
#include <cstdio>
#include <fstream>
#include <sstream>
#include <unistd.h>

#include "bard_ml_problem.h"
#include "meyer_ml_problem.h"
#include "nlls_max_likelihood.h"
#include "function_problem_test_double.h"
#include "fe_disable_exception.h"

//#define VERBOSE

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

// These are declared only for the Lua registration
boost::shared_ptr<IterativeSolver>
nlls_solver_gsl_create(const boost::shared_ptr<CostFunc>& NLLS,
                       int max_cost_function_calls, double dx_tol_abs,
                       double dx_tol_rel, double g_tol, bool vrbs);
boost::shared_ptr<IterativeSolver>
nlls_solver_gsl_lmder_create(const boost::shared_ptr<CostFunc>& NLLS,
                             int max_cost_function_calls, double dx_tol_abs,
                             double dx_tol_rel, double g_tol, bool vrbs);
boost::shared_ptr<IterativeSolver>
nlls_solver_gsl_lmsder_create(const boost::shared_ptr<CostFunc>& NLLS,
                              int max_cost_function_calls, double dx_tol_abs,
                              double dx_tol_rel, double g_tol, bool vrbs);

BOOST_FIXTURE_TEST_SUITE(nlls_solver_gsl, GlobalFixture)

/* convergence check thresholds */
double dx_tol_abs = 1e-5, dx_tol_rel = 1e-5, g_tol = 1e-5;
bool verbose = false;

BOOST_AUTO_TEST_CASE(bard)
{
  Array<double, 1> x0(3);
  x0 = 1.0, 1.0, 1.0;
  boost::shared_ptr<BardNLLSProblem> nlls(new BardNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, dx_tol_abs, dx_tol_rel, g_tol, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Bard function:" << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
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
  BOOST_CHECK(fabs(sum(abs(nlls->gradient() -
                           solver.gradient_at_accepted_points()[iLast]))) <
              1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 10);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0041074) < 0.000001) ||
              (abs(cst - 8.71431) < 0.001));
  if(abs(cst - 0.0041074) < 0.000001) {
    BOOST_CHECK_CLOSE(nlls->parameters()(0), 0.082411, 0.01);
    BOOST_CHECK_CLOSE(nlls->parameters()(1), 1.1330, 0.01);
    BOOST_CHECK_CLOSE(nlls->parameters()(2), 2.3437, 0.01);
  }
}

BOOST_AUTO_TEST_CASE(brown)
{
  Array<double, 1> x0(2);
  x0 = 1.0, 1.0;
  boost::shared_ptr<BrownNLLSProblem> nlls(new BrownNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, dx_tol_abs, dx_tol_rel, g_tol, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Brown function:" << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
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
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 20);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001));
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.0e6, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(1), 2.0e-6, 0.01);
}

BOOST_AUTO_TEST_CASE(freudenstein_roth__a)
{
  Array<double, 1> x0(2);
  x0 = 0.5, -2.0;
  boost::shared_ptr<FreudensteinRothNLLSProblem> nlls(
      new FreudensteinRothNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, dx_tol_abs, dx_tol_rel, g_tol, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Freudenstein/Roth function:"
            << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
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
  BOOST_CHECK(fabs(sum(abs(nlls->gradient() -
                           solver.gradient_at_accepted_points()[iLast]))) <
              1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 20);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001) || (abs(cst - 24.4921) < 0.001));
  if(abs(cst - 0.0) < 0.0000001) {
    BOOST_CHECK_CLOSE(nlls->parameters()(0), 5.0, 0.01);
    BOOST_CHECK_CLOSE(nlls->parameters()(1), 4.0, 0.01);
  } else {
    BOOST_CHECK_CLOSE(nlls->parameters()(0), 11.413, 0.01);
    BOOST_CHECK_CLOSE(nlls->parameters()(1), -0.89681, 0.01);
  }
}

BOOST_AUTO_TEST_CASE(freudenstein_roth__b)
{
  Array<double, 1> x0(2);
  x0 = 6.0, 7.0;
  boost::shared_ptr<FreudensteinRothNLLSProblem> nlls(
      new FreudensteinRothNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, dx_tol_abs, dx_tol_rel, g_tol, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Freudenstein/Roth function:"
            << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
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
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 10);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001) || (abs(cst - 24.4921) < 0.001));
  if(abs(cst - 0.0) < 0.0000001) {
    BOOST_CHECK_CLOSE(nlls->parameters()(0), 5.0, 0.01);
    BOOST_CHECK_CLOSE(nlls->parameters()(1), 4.0, 0.01);
  } else {
    BOOST_CHECK_CLOSE(nlls->parameters()(0), 11.413, 0.01);
    BOOST_CHECK_CLOSE(nlls->parameters()(1), -0.89681, 0.01);
  }
}

BOOST_AUTO_TEST_CASE(helical_valley)
{
  Array<double, 1> x0(3);
  x0 = -1.0, 0.0, 0.0;
  boost::shared_ptr<HelicalValleyNLLSProblem> nlls(
      new HelicalValleyNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, dx_tol_abs, dx_tol_rel, g_tol, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Helical Valley function:"
            << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
  //   for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //      std::cout
  //         << "   ========================================" << std::endl
  //         << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //         << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //         << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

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
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 15);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001));
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.0, 0.01);
  BOOST_CHECK(abs(nlls->parameters()(1) - 0.0) < 0.0000001);
  BOOST_CHECK(abs(nlls->parameters()(2) - 0.0) < 0.0000001);
}

BOOST_AUTO_TEST_CASE(jennrich_sampson)
{
  Array<double, 1> x0(2);
  x0 = 0.3, 0.4;
  boost::shared_ptr<JennrichSampsonNLLSProblem> nlls(
      new JennrichSampsonNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, dx_tol_abs, dx_tol_rel, g_tol, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Jennrich/Sampson function:"
            << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
  //   for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //      std::cout
  //         << "   ========================================" << std::endl
  //         << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //         << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //         << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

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
  BOOST_CHECK(sum(abs(nlls->gradient() -
                      solver.gradient_at_accepted_points()[iLast])) < 1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 25);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK_CLOSE(cst, 62.1813, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 0.2578, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(1), 0.2578, 0.01);
}

BOOST_AUTO_TEST_CASE(meyer)
{
  Array<double, 1> x0(3);
  x0 = 0.02, 4000.0, 250.0;
  boost::shared_ptr<MeyerNLLSProblem> nlls(new MeyerNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 200, dx_tol_abs, dx_tol_rel, g_tol, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Meyer function:" << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
  //   for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //      std::cout
  //         << "   ========================================" << std::endl
  //         << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //         << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //         << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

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
  BOOST_CHECK(fabs(sum(abs(nlls->gradient() -
                           solver.gradient_at_accepted_points()[iLast]))) <
              1e-8);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 140);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK_CLOSE(cst, 43.9729, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 0.0056096, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(1), 6181.35, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(2), 345.224, 0.01);
}

BOOST_AUTO_TEST_CASE(powell)
{
  Array<double, 1> x0(2);
  x0 = 0.0, 1.0;
  boost::shared_ptr<PowellNLLSProblem> nlls(new PowellNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, dx_tol_abs, dx_tol_rel, g_tol, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Powell function:" << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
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
  BOOST_CHECK(fabs(sum(abs(nlls->gradient() -
                           solver.gradient_at_accepted_points()[iLast]))) <
              1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 20);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001));
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.09816e-5, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(1), 9.10615, 0.01);
}

BOOST_AUTO_TEST_CASE(powell_singular)
{
  Array<double, 1> x0(4);
  x0 = 3.0, -1.0, 0.0, 1.0;
  boost::shared_ptr<PowellSingularNLLSProblem> nlls(
      new PowellSingularNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, 1e-21, 1e-21, 1e-21);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Powell Singular function:"
            << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
  //   for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //      std::cout
  //         << "   ========================================" << std::endl
  //         << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //         << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //         << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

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
  BOOST_CHECK(fabs(sum(abs(nlls->gradient() -
                           solver.gradient_at_accepted_points()[iLast]))) <
              1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 30);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001));
  BOOST_CHECK(abs(nlls->parameters()(0) - 0.0) < 0.0000001);
  BOOST_CHECK(abs(nlls->parameters()(1) - 0.0) < 0.0000001);
  BOOST_CHECK(abs(nlls->parameters()(2) - 0.0) < 0.0000001);
  BOOST_CHECK(abs(nlls->parameters()(3) - 0.0) < 0.0000001);
}

BOOST_AUTO_TEST_CASE(rosenbrock2)
{
  Array<double, 1> x0(2);
  x0 = -1.2, 1.0;
  boost::shared_ptr<Rosenbrock2NLLSProblem> nlls(new Rosenbrock2NLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, dx_tol_abs, dx_tol_rel, g_tol, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Rosenbrock function:" << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
  //   for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //      std::cout
  //         << "   ========================================" << std::endl
  //         << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //         << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //         << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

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
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 25);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0) < 0.0000001));
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.0, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(1), 1.0, 0.01);
}

BOOST_AUTO_TEST_CASE(powell_singular_multiple)
{
  Array<double, 1> x0(4);
  x0 = 3.0, -1.0, 0.0, 1.0;
  boost::shared_ptr<PowellSingularNLLSProblem> nlls(
      new PowellSingularNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver1(nlls, 100, 1e-5, 1e-5, 1e-5, verbose);
  NLLSSolverGSL solver2(nlls, 100, 1e-21, 1e-21, 1e-21, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver1.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  BOOST_CHECK_EQUAL(static_cast<int>(solver2.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));

  //   std::cout
  //      << std::endl
  //      << "<<<<<<<<<<<<<<<<<<<<<<<<<<<<<< nlls / solver1 >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
  //      << std::endl;

  solver1.solve();

  int n_f_calls1 = nlls->num_residual_evaluations();
  int n_j_calls1 = nlls->num_jacobian_evaluations();
  double cst1 = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Powell Singular function:"
            << std::endl
            << "   Number of residual function evaluations = " << n_f_calls1
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls1
            << std::endl
            << "   Final solver1 status = " << solver1.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst1 << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
  //   for( int i=0; i<=solver1.num_accepted_steps(); i++ )
  //      std::cout
  //         << "   ========================================" << std::endl
  //         << "   At point["<<i<<"] " << solver1.accepted_points()[i] << std::endl
  //         << "   Cost["<<i<<"] = " << solver1.cost_at_accepted_points()[i] << std::endl
  //         << "   Grad["<<i<<"] = " << solver1.gradient_at_accepted_points()[i] << std::endl;

  BOOST_CHECK_EQUAL(static_cast<int>(solver1.accepted_points().size()),
                    solver1.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(static_cast<int>(solver1.cost_at_accepted_points().size()),
                    solver1.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(
      static_cast<int>(solver1.gradient_at_accepted_points().size()),
      solver1.num_accepted_steps() + 1);

  std::size_t iLast1 = static_cast<std::size_t>(solver1.num_accepted_steps());
  BOOST_CHECK_EQUAL(cst1, solver1.cost_at_accepted_points()[iLast1]);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->parameters() - solver1.accepted_points()[iLast1])), 0.0,
      1e-12);
  BOOST_CHECK_CLOSE(sum(abs(nlls->gradient() -
                            solver1.gradient_at_accepted_points()[iLast1])),
                    0.0, 1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver1.status()),
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls1 < 15);
  BOOST_CHECK(n_j_calls1 <= n_f_calls1);

  //   std::cout
  //      << std::endl
  //      << "<<<<<<<<<<<<<<<<<<<<<<<<<<<<<< nlls / solver2 >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
  //      << std::endl;

  solver2.solve();

  int n_f_calls2 = nlls->num_residual_evaluations();
  int n_j_calls2 = nlls->num_jacobian_evaluations();
  double cst2 = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Powell Singular function:"
            << std::endl
            << "   Number of residual function evaluations = " << n_f_calls2
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls2
            << std::endl
            << "   Final solver2 status = " << solver2.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst2 << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
  //   for( int i=0; i<=solver2.num_accepted_steps(); i++ )
  //      std::cout
  //         << "   ========================================" << std::endl
  //         << "   At point["<<i<<"] " << solver2.accepted_points()[i] << std::endl
  //         << "   Cost["<<i<<"] = " << solver2.cost_at_accepted_points()[i] << std::endl
  //         << "   Grad["<<i<<"] = " << solver2.gradient_at_accepted_points()[i] << std::endl;

  BOOST_CHECK_EQUAL(static_cast<int>(solver2.accepted_points().size()),
                    solver2.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(static_cast<int>(solver2.cost_at_accepted_points().size()),
                    solver2.num_accepted_steps() + 1);
  BOOST_CHECK_EQUAL(
      static_cast<int>(solver2.gradient_at_accepted_points().size()),
      solver2.num_accepted_steps() + 1);

  std::size_t iLast2 = static_cast<std::size_t>(solver2.num_accepted_steps());
  BOOST_CHECK_EQUAL(cst2, solver2.cost_at_accepted_points()[iLast2]);
  BOOST_CHECK_CLOSE(
      sum(abs(nlls->parameters() - solver2.accepted_points()[iLast2])), 0.0,
      1e-12);
  BOOST_CHECK(fabs(sum(abs(nlls->gradient() -
                           solver2.gradient_at_accepted_points()[iLast2]))) <
              1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver2.status()),
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls2 < 30);
  BOOST_CHECK(n_j_calls2 <= n_f_calls2);
  BOOST_CHECK((abs(cst2 - 0.0) < 0.0000001));
  BOOST_CHECK(abs(nlls->parameters()(0) - 0.0) < 0.0000001);
  BOOST_CHECK(abs(nlls->parameters()(1) - 0.0) < 0.0000001);
  BOOST_CHECK(abs(nlls->parameters()(2) - 0.0) < 0.0000001);
  BOOST_CHECK(abs(nlls->parameters()(3) - 0.0) < 0.0000001);

  // Last point recorded by the first solver must be the
  // same as the first point recorded by the second solver.
  //
  BOOST_CHECK_EQUAL(solver1.cost_at_accepted_points()[iLast1],
                    solver2.cost_at_accepted_points()[0]);
  BOOST_CHECK_CLOSE(sum(abs(solver1.accepted_points()[iLast1] -
                            solver2.accepted_points()[0])),
                    0.0, 1e-12);
  BOOST_CHECK_CLOSE(sum(abs(solver1.gradient_at_accepted_points()[iLast1] -
                            solver2.gradient_at_accepted_points()[0])),
                    0.0, 1e-12);
}

//  The case tests interfacing of
//  maximum-likelihood/nlls-problem/nlls-solver
BOOST_AUTO_TEST_CASE(bard_ml)
{
  Array<double, 1> x0(3);
  x0 = 1.0, 1.0, 1.0;
  Array<double, 1> measurement(15);
  Array<double, 1> measurement_error_cov(15);
  measurement = 0.14, 0.18, 0.22, 0.25, 0.29, 0.32, 0.35, 0.39, 0.37, 0.58,
  0.73, 0.96, 1.34, 2.10, 4.39;
  measurement_error_cov = 1.0;

  boost::shared_ptr<BardMLProblem> ml(
      new BardMLProblem(measurement, measurement_error_cov));
  boost::shared_ptr<NLLSMaxLikelihood> nlls(new NLLSMaxLikelihood(ml));
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, dx_tol_abs, dx_tol_rel, g_tol, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Bard/ML function:" << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
  //   for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //      std::cout
  //         << "   ========================================" << std::endl
  //         << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //         << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //         << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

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
  BOOST_CHECK(fabs(sum(abs(nlls->gradient() -
                           solver.gradient_at_accepted_points()[iLast]))) <
              1e-12);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 10);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK((abs(cst - 0.0041074) < 0.000001) ||
              (abs(cst - 8.71431) < 0.001));
  if(abs(cst - 0.0041074) < 0.000001) {
    BOOST_CHECK_CLOSE(nlls->parameters()(0), 0.082411, 0.01);
    BOOST_CHECK_CLOSE(nlls->parameters()(1), 1.1330, 0.01);
    BOOST_CHECK_CLOSE(nlls->parameters()(2), 2.3437, 0.01);
  }
}

//  The case tests interfacing of
//  maximum-likelihood/nlls-problem/nlls-solver
BOOST_AUTO_TEST_CASE(meyer_ml)
{
  Array<double, 1> x0(3);
  x0 = 0.02, 4000.0, 250.0;
  Array<double, 1> measurement(16);
  Array<double, 1> measurement_error_cov(16);
  measurement = 34780.0, 28610.0, 23650.0, 19630.0, 16370.0, 13720.0, 11540.0,
  9744.0, 8261.0, 7030.0, 6005.0, 5147.0, 4427.0, 3820.0, 3307.0, 2872.0;
  measurement_error_cov = 1.0;

  boost::shared_ptr<MeyerMLProblem> ml(
      new MeyerMLProblem(measurement, measurement_error_cov));
  boost::shared_ptr<NLLSMaxLikelihood> nlls(new NLLSMaxLikelihood(ml));
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 200, dx_tol_abs, dx_tol_rel, g_tol, verbose);
  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::UNTRIED));
  solver.solve();

  int n_f_calls = nlls->num_residual_evaluations();
  int n_j_calls = nlls->num_jacobian_evaluations();
  double cst = nlls->cost();

#ifdef VERBOSE
  std::cout << "Testing NLLSSolverGSL with Meyer/ML function:" << std::endl
            << "   Number of residual function evaluations = " << n_f_calls
            << std::endl
            << "   Number of jacobian function evaluations = " << n_j_calls
            << std::endl
            << "   Final solver status = " << solver.status_str() << std::endl
            << "   Final problem status (point) = " << nlls->parameters()
            << std::endl
            << "   Final problem status (cost value) = " << cst << std::endl
            << "   Final problem status (gradient) = " << nlls->gradient()
            << std::endl;
#endif
  //   for( int i=0; i<=solver.num_accepted_steps(); i++ )
  //      std::cout
  //         << "   ========================================" << std::endl
  //         << "   At point["<<i<<"] " << solver.accepted_points()[i] << std::endl
  //         << "   Cost["<<i<<"] = " << solver.cost_at_accepted_points()[i] << std::endl
  //         << "   Grad["<<i<<"] = " << solver.gradient_at_accepted_points()[i] << std::endl;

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
  BOOST_CHECK(fabs(sum(abs(nlls->gradient() -
                           solver.gradient_at_accepted_points()[iLast]))) <
              1e-8);

  BOOST_CHECK_EQUAL(static_cast<int>(solver.status()),
                    static_cast<int>(NLLSSolverGSL::SUCCESS));
  BOOST_CHECK(n_f_calls < 140);
  BOOST_CHECK(n_j_calls <= n_f_calls);
  BOOST_CHECK_CLOSE(cst, 43.9729, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 0.0056096, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(1), 6181.35, 0.01);
  BOOST_CHECK_CLOSE(nlls->parameters()(2), 345.224, 0.01);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(gsl_lsp_fdf)
{
  // The combined residual and jacobian call gives what the problem does
  BrownNLLSProblem p;
  Array<double, 1> x(2);
  x = 1.0, 1.0;
  gsl_multifit_function_fdf f = gsl_get_lsp_fdf(&p);
  gsl_vector* gx = gsl_vector_alloc(f.p);
  gsl_vector* gf = gsl_vector_alloc(f.n);
  gsl_matrix* gj = gsl_matrix_alloc(f.n, f.p);
  for(int i = 0; i < 2; ++i)
    gsl_vector_set(gx, static_cast<std::size_t>(i), x(i));
  BOOST_CHECK_EQUAL(f.fdf(gx, f.params, gf, gj), GSL_SUCCESS);
  Array<double, 1> res(p.residual_x(x));
  Array<double, 2> jac(p.jacobian_x(x));
  for(int i = 0; i < res.rows(); ++i) {
    BOOST_CHECK_CLOSE(gsl_vector_get(gf, static_cast<std::size_t>(i)), res(i),
                      1e-10);
    for(int j = 0; j < jac.cols(); ++j)
      BOOST_CHECK_CLOSE(gsl_matrix_get(gj, static_cast<std::size_t>(i),
                                       static_cast<std::size_t>(j)),
                        jac(i, j), 1e-10);
  }
  gsl_vector_free(gx);
  gsl_vector_free(gf);
  gsl_matrix_free(gj);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(create_functions)
{
  // The three flavours of GSL solver, made the way the Lua registration
  // does, all find the Brown minimum
  using creator = boost::shared_ptr<IterativeSolver> (*)(
      const boost::shared_ptr<CostFunc>&, int, double, double, double, bool);
  creator c[3] = {nlls_solver_gsl_create, nlls_solver_gsl_lmder_create,
                  nlls_solver_gsl_lmsder_create};
  const char* name[3] = {"NLLSSolverGSL", "NLLSSolverGSLLMDER",
                         "NLLSSolverGSLLMSDER"};
  for(int k = 0; k < 3; ++k) {
    Array<double, 1> x0(2);
    x0 = 1.0, 1.0;
    boost::shared_ptr<BrownNLLSProblem> nlls(new BrownNLLSProblem);
    nlls->parameters(x0);
    boost::shared_ptr<IterativeSolver> solver =
        c[k](nlls, 100, dx_tol_abs, dx_tol_rel, g_tol, false);
    BOOST_CHECK_EQUAL(solver->print_to_string(), name[k]);
    solver->solve();
    BOOST_CHECK_EQUAL(static_cast<int>(solver->status()),
                      static_cast<int>(NLLSSolverGSL::SUCCESS));
    BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.0e6, 0.01);
    BOOST_CHECK_CLOSE(nlls->parameters()(1), 2.0e-6, 0.01);
    BOOST_CHECK(nlls->cost() < 1e-7);
  }
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(verbose_print_state)
{
  Array<double, 1> x0(2);
  x0 = 1.0, 1.0;
  boost::shared_ptr<BrownNLLSProblem> nlls(new BrownNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, dx_tol_abs, dx_tol_rel, g_tol, true);
  std::string out = capture_stdout([&]() { solver.solve(); });
  BOOST_CHECK(out.contains("Solver 'lmsder';  iter ="));
  BOOST_CHECK(out.contains("Where x is"));
  BOOST_CHECK(out.contains("The gradient g(x) is"));
}

// The residual is a NaN at the point the first step tries. This solver did it right.
// Origin: review pass 1, VI-1
BOOST_AUTO_TEST_CASE(nan_at_trial_point)
{
  FeDisableException disable_fp;
  boost::shared_ptr<FunctionProblem> p = nan_at_trial();
  NLLSSolverGSL solver(p, 100);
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
  NLLSSolverGSL solver(p, 100);
  solver.solve();
  BOOST_CHECK_EQUAL(solver.status_str(), std::string("STALLED"));
  BOOST_CHECK_EQUAL(p->parameters()(0), 0.0);
  BOOST_CHECK_EQUAL(solver.cost_at_accepted_points().back(), 0.5);
}

// The last step tried is short because the trust region is, which says
// nothing about a minimum, also when the tolerance is larger than it.
// Origin: review of the 1.12 backports of review pass 1, I19
BOOST_AUTO_TEST_CASE(no_step_accepted_loose_tolerance)
{
  boost::shared_ptr<FunctionProblem> p = wrong_jacobian();
  NLLSSolverGSL solver(p, 100, 1e-2, 1e-2);
  solver.solve();
  BOOST_CHECK_EQUAL(solver.status_str(), std::string("STALLED"));
  BOOST_CHECK_EQUAL(p->parameters()(0), 0.0);
}

// A start at the solution is a success, though no step can improve it
// Origin: review pass 1, I19
BOOST_AUTO_TEST_CASE(start_at_solution)
{
  boost::shared_ptr<FunctionProblem> p = nan_at_trial();
  Array<double, 1> x0(2);
  x0 = std::exp(-3.0), 2;
  p->parameters(x0);
  NLLSSolverGSL solver(p, 100);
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
  NLLSSolverGSL solver(p, 100);
  solver.solve();
  BOOST_CHECK_EQUAL(solver.status_str(), std::string("ERROR"));
}

// Fewer residuals than parameters: GSL's error handler ended the process
// Origin: review pass 1, I12
BOOST_AUTO_TEST_CASE(fewer_residuals_than_parameters)
{
  boost::shared_ptr<FunctionProblem> p = nan_at_trial();
  p->nres = 1;
  NLLSSolverGSL solver(p, 100);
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
  NLLSSolverGSL solver(p, 100);
  solver.solve();
  BOOST_CHECK_EQUAL(solver.status_str(), std::string("ERROR"));
}

BOOST_AUTO_TEST_SUITE_END()
