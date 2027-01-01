#include "connor_solver.h"
#include "chisq_convergence.h"
#include "connor_convergence.h"
#include "model_measure_test_double.h"
#include "locale_test_support.h"
#include "unit_test_support.h"
#include <cstdio>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(connor_solver, GlobalFixture)

// This is a simple nonlinear problem that has the solution 1, 2, 3,
// 4, 5.
class CostFunctionTest : public CostFunction {
public:
  void cost_function(const blitz::Array<double, 1>& x,
                     blitz::Array<double, 1>& Residual,
                     blitz::Array<double, 1>& Se,
                     blitz::Array<double, 2>& Jacobian) const override
  {
    Jacobian.resize(10, 5);
    Jacobian = 0;
    Jacobian(0, 0) = 2 * x(0);
    Jacobian(1, 1) = 2 * x(1);
    Jacobian(2, 2) = 2 * x(2);
    Jacobian(3, 3) = 2 * x(3);
    Jacobian(4, 4) = 2 * x(4);
    Jacobian(5, 0) = 1.0;
    Jacobian(5, 1) = 1.0;
    Jacobian(6, 1) = 1.0;
    Jacobian(6, 2) = 1.0;
    Jacobian(7, 1) = 2.0;
    Jacobian(7, 3) = 1.0;
    Jacobian(8, 3) = 2.0;
    Jacobian(8, 4) = -1.0;
    Jacobian(9, 2) = 2.0;
    Jacobian(9, 3) = 1.0;
    Residual.resize(10);
    Residual = (x(0) * x(0) - 1), (x(1) * x(1) - 4), (x(2) * x(2) - 9),
    (x(3) * x(3) - 16), (x(4) * x(4) - 25), (x(0) + x(1) - 3),
    (x(1) + x(2) - 5), (2 * x(1) + x(3) - 8), (2 * x(3) - x(4) - 3),
    (2 * x(2) + x(3) - 10);
    Se.resize(10);
    Se = 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6;
  }
  void print(std::ostream& Os) const override { Os << "CostFunctionTest"; }
};

// This is CostFunctionTest but with an extra ignored parameter. This
// should go to the apriori and stick there.
class CostFunctionRankDegenerate : public CostFunction {
public:
  void cost_function(const blitz::Array<double, 1>& x,
                     blitz::Array<double, 1>& Residual,
                     blitz::Array<double, 1>& Se,
                     blitz::Array<double, 2>& Jacobian) const override
  {
    Jacobian.resize(10, 6);
    Jacobian = 0;
    Jacobian(0, 0) = 2 * x(0);
    Jacobian(1, 1) = 2 * x(1);
    Jacobian(2, 2) = 2 * x(2);
    Jacobian(3, 3) = 2 * x(3);
    Jacobian(4, 4) = 2 * x(4);
    Jacobian(5, 0) = 1.0;
    Jacobian(5, 1) = 1.0;
    Jacobian(6, 1) = 1.0;
    Jacobian(6, 2) = 1.0;
    Jacobian(7, 1) = 2.0;
    Jacobian(7, 3) = 1.0;
    Jacobian(8, 3) = 2.0;
    Jacobian(8, 4) = -1.0;
    Jacobian(9, 2) = 2.0;
    Jacobian(9, 3) = 1.0;
    Residual.resize(10);
    Residual = (x(0) * x(0) - 1), (x(1) * x(1) - 4), (x(2) * x(2) - 9),
    (x(3) * x(3) - 16), (x(4) * x(4) - 25), (x(0) + x(1) - 3),
    (x(1) + x(2) - 5), (2 * x(1) + x(3) - 8), (2 * x(3) - x(4) - 3),
    (2 * x(2) + x(3) - 10);
    Se.resize(10);
    Se = 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6, 1e-6;
  }
  void print(std::ostream& Os) const override { Os << "CostFunctionTest"; }
};

BOOST_AUTO_TEST_CASE(basic)
{
  ConnorSolver cs(boost::shared_ptr<CostFunction>(new CostFunctionTest),
                  boost::shared_ptr<ConvergenceCheck>(new ChisqConvergence));
  Array<double, 1> initial_guess(5);
  Array<double, 1> apriori(5);
  Array<double, 2> apriori_cov(5, 5);
  apriori_cov = 0;
  apriori_cov(0, 0) = 1;
  apriori_cov(1, 1) = 1;
  apriori_cov(2, 2) = 1;
  apriori_cov(3, 3) = 1;
  apriori_cov(4, 4) = 1;
  apriori = 1, 2, 3, 4, 5;
  initial_guess = 2, 3, 4, 5, 6;
  cs.solve(initial_guess, apriori, apriori_cov);
  BOOST_CHECK_CLOSE(cs.x_solution()(0), 1.0, 1e-2);
  BOOST_CHECK_CLOSE(cs.x_solution()(1), 2.0, 1e-2);
  BOOST_CHECK_CLOSE(cs.x_solution()(2), 3.0, 1e-2);
  BOOST_CHECK_CLOSE(cs.x_solution()(3), 4.0, 1e-2);
  BOOST_CHECK_CLOSE(cs.x_solution()(4), 5.0, 1e-2);
}

// Origin: plan F0 step 6a, bug list row 38. gamma and gamma_last_step
// were left uninitialized until solve(), so a solver serialized before
// it ran (as the configuration fixtures are) wrote whatever was in
// memory.
BOOST_AUTO_TEST_CASE(gamma_before_solve)
{
  auto cs = boost::make_shared<ConnorSolver>(
      boost::shared_ptr<CostFunction>(new CostFunctionTest),
      boost::shared_ptr<ConvergenceCheck>(new ChisqConvergence), 10.0);
  BOOST_CHECK_EQUAL(cs->gamma_last_step(), 0.0);
}

BOOST_AUTO_TEST_CASE(rank_deficient)
{
  ConnorSolver cs(
      boost::shared_ptr<CostFunction>(new CostFunctionRankDegenerate),
      boost::shared_ptr<ConvergenceCheck>(new ChisqConvergence));
  Array<double, 1> initial_guess(6);
  Array<double, 1> apriori(6);
  Array<double, 2> apriori_cov(6, 6);
  apriori_cov = 0;
  apriori_cov(0, 0) = 1;
  apriori_cov(1, 1) = 1;
  apriori_cov(2, 2) = 1;
  apriori_cov(3, 3) = 1;
  apriori_cov(4, 4) = 1;
  apriori_cov(5, 5) = 1e-6;
  apriori = 1, 2, 3, 4, 5, 6;
  initial_guess = 2, 3, 4, 5, 6, 6;
  cs.solve(initial_guess, apriori, apriori_cov);
  BOOST_CHECK_CLOSE(cs.x_solution()(0), 1.0, 1e-2);
  BOOST_CHECK_CLOSE(cs.x_solution()(1), 2.0, 1e-2);
  BOOST_CHECK_CLOSE(cs.x_solution()(2), 3.0, 1e-2);
  BOOST_CHECK_CLOSE(cs.x_solution()(3), 4.0, 1e-2);
  BOOST_CHECK_CLOSE(cs.x_solution()(4), 5.0, 1e-2);
  BOOST_CHECK_CLOSE(cs.x_solution()(5), 6.0, 1e-2);
}

BOOST_AUTO_TEST_CASE(do_inversion_test)
{
  // We get the expected results here by running the old Fortran
  // version and capturing the calculated values. We make sure that we
  // are calculating the same values with the new code.
  ConnorSolver cs(
      boost::shared_ptr<CostFunction>(new CostFunctionRankDegenerate),
      boost::shared_ptr<ConvergenceCheck>(new ChisqConvergence));
  blitz::Array<double, 1> dx;
  blitz::Array<double, 2> kt_se_m1_k;
  cs.test_do_inversion(test_data_dir() +
                           "expected/connor_solver/connor_save.txt",
                       dx, kt_se_m1_k);
  FitStatistic fstat = cs.fit_statistic();
  BOOST_CHECK_CLOSE(fstat.d_sigma_sq_scaled, 2898.0253091504742, 1e-4);
  BOOST_CHECK_CLOSE(fstat.d_sigma_sq, 310088.73232535017, 1e-4);
  BOOST_CHECK_CLOSE(fstat.gamma2(), 310323.31238974462, 1e-4);
  BOOST_CHECK_CLOSE(fstat.gamma2_fc(), 68.272218668209760, 1e-4);
  BOOST_CHECK_CLOSE(fstat.chisq_apriori, 0.0, 1e-4);
  BOOST_CHECK_CLOSE(fstat.chisq_measured, 310323.31238974462, 1e-4);
  BOOST_CHECK_CLOSE(fstat.chisq_apriori_fc, 16.630739518037689, 1e-4);
  BOOST_CHECK_CLOSE(fstat.chisq_measured_fc, 51.641434095666973, 1e-4);
  BOOST_CHECK_CLOSE(dx(10), -1.9295747636982488e-06, 1e-4);
  BOOST_CHECK_CLOSE(dx(20), -493.30933006057325, 1e-4);
  BOOST_CHECK_CLOSE(dx(21), -4.5497933230390259, 1e-4);
  BOOST_CHECK_CLOSE(dx(30), 0.63245395057915621, 1e-4);
  BOOST_CHECK_CLOSE(kt_se_m1_k(0, 0), 29584028.051484555, 1e-4);
  BOOST_CHECK_CLOSE(kt_se_m1_k(0, 1), 55199185.339754276, 1e-4);
  BOOST_CHECK_CLOSE(kt_se_m1_k(1, 1), 108736851.88356204, 1e-4);
}

BOOST_AUTO_TEST_CASE(averaging_kernel_test)
{
  // This data comes from running a test case to the end, and then
  // saving the state. We restore the state to ConnorSolver (so it is
  // like we just finished this long convergence calculation), and
  // check that we then calculate the averaging kernel correctly.
  ConnorSolver cs(
      boost::shared_ptr<CostFunction>(new CostFunctionRankDegenerate),
      boost::shared_ptr<ConvergenceCheck>(new ChisqConvergence));
  IfstreamCs in(test_data_dir() + "in/solver/connor_converged");
  in >> cs;

  Array<double, 2> ak(cs.averaging_kernel());

  if(false) {
    // write out expected values
    std::cerr << std::setprecision(20) << std::scientific;
    std::cerr << "double ak_0_0 = " << ak(0, 0) << ";" << '\n';
    std::cerr << "double ak_0_1 = " << ak(0, 1) << ";" << '\n';
    std::cerr << "double ak_1_1 = " << ak(1, 1) << ";" << '\n';
    std::cerr << "double ak_1_2 = " << ak(1, 2) << ";" << '\n';
  }

  double ak_0_0 = 2.60450323353874073785e-04;
  double ak_0_1 = 2.94670140053263280612e-04;
  double ak_1_1 = 4.99260714931101020481e-03;
  double ak_1_2 = 4.30065525501516481705e-03;

  BOOST_CHECK_CLOSE(ak(0, 0), ak_0_0, 2e-3);
  BOOST_CHECK_CLOSE(ak(0, 1), ak_0_1, 2e-3);
  BOOST_CHECK_CLOSE(ak(1, 1), ak_1_1, 2e-3);
  BOOST_CHECK_CLOSE(ak(1, 2), ak_1_2, 2e-3);
}

// This data comes from a test with a nondiagonal covariance
// matrix. This checks the correct handling of the apriori
// covariance matrix with a degenerate jacobian
BOOST_AUTO_TEST_CASE(nondiagonal_cov)
{
  // We get the expected results here by running the old Fortran
  // version and capturing the calculated values. We make sure that we
  // are calculating the same values with the new code.
  ConnorSolver cs(
      boost::shared_ptr<CostFunction>(new CostFunctionRankDegenerate),
      boost::shared_ptr<ConvergenceCheck>(new ChisqConvergence));
  blitz::Array<double, 1> dx;
  blitz::Array<double, 2> kt_se_m1_k;
  cs.test_do_inversion(test_data_dir() +
                           "expected/connor_solver/connor_nondiagonal_cov.txt",
                       dx, kt_se_m1_k);
  BOOST_CHECK_CLOSE(dx(10), 1.80693604E-05, 1e-2);
}

// Origin: plan FT4, triage A10. The cases below use small problems
// with known answers, so the solution, its covariance and the
// convergence and divergence paths of solve() are checked against
// values that don't come from the solver.

namespace {
// Linear: residual A x + b - y, with
//   A = [1 2; 0 1; 3 -1], b = [0.5 -1 2], y = [5 1.5 2],
//   Se = [0.25 1 4], xa = [0.5 1.5], Sa = [4 2; 2 5].
// The maximum a posteriori solution is (numpy, closed form)
//   x = xa + (A^T Se^-1 A + Sa^-1)^-1 A^T Se^-1 (y - b - A xa)
//     = [0.5916849548890516 1.976956839795172],
// its covariance [17.5 -7.125; -7.125 6.5625] / 64.078125 (worked by
// hand in max_a_posteriori_standard_test.cc).
class LinearCost : public CostFunction {
public:
  LinearCost() : a(3, 2), b(3), y(3), se(3)
  {
    a = 1, 2, 0, 1, 3, -1;
    b = 0.5, -1, 2;
    y = 5, 1.5, 2;
    se = 0.25, 1, 4;
  }
  void cost_function(const Array<double, 1>& X, Array<double, 1>& Residual,
                     Array<double, 1>& Se,
                     Array<double, 2>& Jacobian) const override
  {
    firstIndex i1;
    secondIndex i2;
    ++ncall;
    Residual.resize(3);
    Residual = sum(a(i1, i2) * X(i2), i2) + b - y;
    Se.resize(3);
    Se = se;
    Jacobian.resize(3, 2);
    Jacobian = a;
  }
  void print(std::ostream& Os) const override { Os << "LinearCost"; }
  Array<double, 2> a;
  Array<double, 1> b, y, se;
  mutable int ncall = 0;
};

// Strongly nonlinear in one variable: residual
// [exp(x) - 1, 2 (exp(x) - 1)], Se = [0.01 0.01]. A Gauss-Newton step
// from x = -3 goes to x = 16, where the cost is far larger, so the
// solver has to throw steps away and raise gamma.
class ExpCost : public CostFunction {
public:
  void cost_function(const Array<double, 1>& X, Array<double, 1>& Residual,
                     Array<double, 1>& Se,
                     Array<double, 2>& Jacobian) const override
  {
    double e = exp(X(0));
    Residual.resize(2);
    Residual = e - 1, 2 * (e - 1);
    Se.resize(2);
    Se = 0.01;
    Jacobian.resize(2, 1);
    Jacobian = e, 2 * e;
  }
  void print(std::ostream& Os) const override { Os << "ExpCost"; }
};

class CountIteration : public Observer<ConnorSolver> {
public:
  void notify_update(const ConnorSolver&) override { ++n; }
  int n = 0;
};

// ConnorConvergence needs a forward model only for the band layout of
// the residual in evaluate_quality.
boost::shared_ptr<ConvergenceCheck> connor_conv(int Npix, double Threshold,
                                                int Max_iteration,
                                                int Max_divergence,
                                                double Max_chisq)
{
  Array<double, 2> a(Npix, 1);
  Array<double, 1> b(Npix), wn(Npix);
  a = 0;
  b = 0;
  wn = tensor::i + 1.0;
  auto fm = boost::make_shared<TestLinearForwardModel>(
      boost::make_shared<TestModelState>(1), a, b, b, wn);
  return boost::make_shared<ConnorConvergence>(fm, Threshold, Max_iteration,
                                               Max_divergence, Max_chisq);
}

void linear_apriori(Array<double, 1>& Xa, Array<double, 2>& Sa)
{
  Xa.resize(2);
  Sa.resize(2, 2);
  Xa = 0.5, 1.5;
  Sa = 4, 2, 2, 5;
}
}

BOOST_AUTO_TEST_CASE(linear_known_answer)
{
  auto cf = boost::make_shared<LinearCost>();
  ConnorSolver cs(cf, connor_conv(3, 1e-6, 10, 4, 1.0));
  CountIteration cnt;
  cs.add_observer(cnt);
  Array<double, 1> xa, ig(2);
  Array<double, 2> sa;
  linear_apriori(xa, sa);
  ig = -3, 7;
  BOOST_CHECK(cs.solve(ig, xa, sa));
  Array<double, 1> xexpect(2);
  xexpect = 0.5916849548890516, 1.976956839795172;
  BOOST_CHECK_MATRIX_CLOSE_TOL(cs.x_solution(), xexpect, 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(cs.x_solution_zero_unused(), xexpect, 1e-10);
  BOOST_CHECK_EQUAL(cs.x_solution_size(), 2);
  // One Gauss-Newton step solves a linear problem; the next sees a step
  // of 0 and stops.
  BOOST_CHECK_EQUAL(cs.number_iteration(), 2);
  BOOST_CHECK_EQUAL(cs.number_divergent(), 0);
  BOOST_CHECK_EQUAL(cnt.n, 2);
  BOOST_CHECK_EQUAL(cf->ncall, 2);
  BOOST_CHECK(cs.fit_statistic().fit_succeeded);
  BOOST_CHECK_EQUAL(cs.outcome_flag(),
                    static_cast<int>(FitStatistic::CONVERGE_ALL_BAND_OK));
  Array<double, 2> spost(2, 2);
  spost = 17.5, -7.125, -7.125, 6.5625;
  spost /= 64.078125;
  BOOST_CHECK_MATRIX_CLOSE_TOL(cs.aposteriori_covariance(), spost, 1e-12);
  Array<double, 1> unc(2);
  unc = sqrt(spost(0, 0)), sqrt(spost(1, 1));
  BOOST_CHECK_MATRIX_CLOSE_TOL(cs.x_solution_uncertainty(), unc, 1e-12);
  // Averaging kernel S_post K^T Se^-1 K (numpy).
  Array<double, 2> ak(2, 2);
  ak = 0.9007559131919046, 0.06193611314313624, 0.0475493782004389,
  0.960497439648866;
  BOOST_CHECK_MATRIX_CLOSE_TOL(cs.averaging_kernel(), ak, 1e-12);
  BOOST_CHECK_MATRIX_CLOSE(cs.x_apriori(), xa);
  BOOST_CHECK_MATRIX_CLOSE_TOL(cs.apriori_covariance(), sa, 1e-12);
  Array<double, 1> sig(2);
  sig = 2, sqrt(5.0);
  BOOST_CHECK_MATRIX_CLOSE(cs.x_apriori_uncertainty(), sig);
  // Scaled by sigma_ap: Sa / (sigma sigma^T), inverted.
  Array<double, 2> sas(2, 2);
  sas = 1, 2 / (2 * sqrt(5.0)), 2 / (2 * sqrt(5.0)), 1;
  double det = 1 - sas(0, 1) * sas(0, 1);
  Array<double, 2> sas_inv(2, 2);
  sas_inv = 1 / det, -sas(0, 1) / det, -sas(0, 1) / det, 1 / det;
  BOOST_CHECK_MATRIX_CLOSE_TOL(cs.apriori_covariance_inv_norm(), sas_inv,
                               1e-12);
  BOOST_CHECK_MATRIX_CLOSE(cs.jacobian(), cf->a);
  BOOST_CHECK_MATRIX_CLOSE(cs.residual_covariance_diagonal(), cf->se);
  Array<double, 1> rexpect(3);
  rexpect = 0.5916849548890516 + 2 * 1.976956839795172 + 0.5 - 5,
  1.976956839795172 - 1 - 1.5,
  3 * 0.5916849548890516 - 1.976956839795172 + 2 - 2;
  BOOST_CHECK_MATRIX_CLOSE_TOL(cs.residual(), rexpect, 1e-10);
  // The last step was (nearly) 0.
  BOOST_CHECK(max(abs(cs.x_update())) < 1e-10);
  BOOST_CHECK(cs.cost_function() == cf);
  BOOST_CHECK_EQUAL(cs.print_to_string(), "ConnorSolver");
  cs.remove_observer(cnt);
}

BOOST_AUTO_TEST_CASE(band_not_ok)
{
  // The chisq per band at the solution is 0.0974 (numpy): with a
  // maximum of 0.05 the fit converges but the band isn't OK.
  ConnorSolver cs(boost::make_shared<LinearCost>(),
                  connor_conv(3, 1e-6, 10, 4, 0.05));
  Array<double, 1> xa, ig(2);
  Array<double, 2> sa;
  linear_apriori(xa, sa);
  ig = xa;
  BOOST_CHECK(cs.solve(ig, xa, sa));
  BOOST_CHECK_EQUAL(cs.outcome_flag(),
                    static_cast<int>(FitStatistic::CONVERGE_NOT_ALL_BAND_OK));
}

BOOST_AUTO_TEST_CASE(exceed_max_iteration)
{
  // A threshold of 0 is never reached. (A third iteration would see no
  // decrease of the cost at the solution and count divergent steps.)
  ConnorSolver cs(boost::make_shared<LinearCost>(),
                  connor_conv(3, 0.0, 2, 4, 1.0));
  Array<double, 1> xa, ig(2);
  Array<double, 2> sa;
  linear_apriori(xa, sa);
  ig = -3, 7;
  BOOST_CHECK(!cs.solve(ig, xa, sa));
  BOOST_CHECK_EQUAL(cs.number_iteration(), 2);
  BOOST_CHECK(!cs.fit_statistic().fit_succeeded);
  BOOST_CHECK_EQUAL(cs.outcome_flag(),
                    static_cast<int>(FitStatistic::EXCEED_MAX_ITERATION));
  // evaluate_quality refuses a fit that didn't succeed.
  FitStatistic fs = cs.fit_statistic();
  BOOST_CHECK_THROW(cs.convergence_check()->evaluate_quality(
                        fs, cs.residual(), cs.residual_covariance_diagonal()),
                    Exception);
}

BOOST_AUTO_TEST_CASE(divergent_steps)
{
  ConnorSolver cs(boost::make_shared<ExpCost>(),
                  connor_conv(2, 1e-8, 50, 20, 1.0));
  CountIteration cnt;
  cs.add_observer(cnt);
  Array<double, 1> xa(1), ig(1);
  Array<double, 2> sa(1, 1);
  xa = 0.5;
  sa = 100;
  ig = -3;
  BOOST_CHECK(cs.solve(ig, xa, sa));
  BOOST_TEST_MESSAGE("iterations " << cs.number_iteration() << ", divergent "
                                   << cs.number_divergent() << ", gamma "
                                   << cs.gamma_last_step());
  BOOST_CHECK(cs.number_divergent() > 0);
  // Each step, accepted or not, notifies.
  BOOST_CHECK_EQUAL(cnt.n, cs.number_iteration() + cs.number_divergent());
  // At the solution the gradient of the cost
  //   K^T Se^-1 r(x) + Sa^-1 (x - xa)
  // is 0.
  double x = cs.x_solution()(0);
  double e = exp(x);
  double grad = (e * (e - 1) + 2 * e * 2 * (e - 1)) / 0.01 + (x - xa(0)) / 100;
  BOOST_CHECK_SMALL(grad, 1e-3);
  BOOST_CHECK_SMALL(x, 1e-3);
  BOOST_CHECK(x > 0);
  cs.remove_observer(cnt);
}

BOOST_AUTO_TEST_CASE(exceed_max_divergent)
{
  ConnorSolver cs(boost::make_shared<ExpCost>(),
                  connor_conv(2, 1e-8, 50, 1, 1.0));
  Array<double, 1> xa(1), ig(1);
  Array<double, 2> sa(1, 1);
  xa = 0.5;
  sa = 100;
  ig = -3;
  BOOST_CHECK(!cs.solve(ig, xa, sa));
  BOOST_CHECK_EQUAL(cs.outcome_flag(),
                    static_cast<int>(FitStatistic::EXCEED_MAX_DIVERGENT));
  BOOST_CHECK(!cs.fit_statistic().fit_succeeded);
  // The first step diverged, so we are where we started
  // Origin: bug 316, the review of Phase FD
  BOOST_CHECK_CLOSE(cs.x_solution()(0), -3.0, 1e-10);
  BOOST_CHECK_CLOSE(cs.fit_statistic().chisq_apriori, 3.5 * 3.5 / 100, 1e-8);
}

BOOST_AUTO_TEST_CASE(gamma_initial)
{
  // A large initial gamma takes shorter steps, so more iterations, to
  // the same answer.
  ConnorSolver cs(boost::make_shared<LinearCost>(),
                  connor_conv(3, 1e-10, 50, 4, 1.0), 100.0);
  Array<double, 1> xa, ig(2);
  Array<double, 2> sa;
  linear_apriori(xa, sa);
  ig = -3, 7;
  BOOST_CHECK(cs.solve(ig, xa, sa));
  BOOST_CHECK(cs.number_iteration() > 2);
  Array<double, 1> xexpect(2);
  xexpect = 0.5916849548890516, 1.976956839795172;
  BOOST_CHECK_MATRIX_CLOSE_TOL(cs.x_solution(), xexpect, 1e-4);
}

BOOST_AUTO_TEST_CASE(bad_size)
{
  ConnorSolver cs(boost::make_shared<LinearCost>(),
                  connor_conv(3, 1e-6, 10, 4, 1.0));
  Array<double, 1> xa, ig(3);
  Array<double, 2> sa, sa3(3, 3);
  linear_apriori(xa, sa);
  ig = 0;
  sa3 = 0;
  BOOST_CHECK_THROW(cs.solve(ig, xa, sa), Exception);
  BOOST_CHECK_THROW(cs.solve(xa, xa, sa3), Exception);
}

BOOST_AUTO_TEST_CASE(state_round_trip)
{
  ConnorSolver cs(boost::make_shared<LinearCost>(),
                  connor_conv(3, 1e-6, 10, 4, 1.0));
  Array<double, 1> xa, ig(2);
  Array<double, 2> sa;
  linear_apriori(xa, sa);
  ig = -3, 7;
  cs.solve(ig, xa, sa);
  ConnorSolver cs2(boost::make_shared<LinearCost>(),
                   connor_conv(3, 1e-6, 10, 4, 1.0));
  cs2.state(cs.state());
  BOOST_CHECK_EQUAL(cs.state()->print_to_string(), "ConnorSolverState");
  BOOST_CHECK_MATRIX_CLOSE(cs2.x_solution(), cs.x_solution());
  BOOST_CHECK_MATRIX_CLOSE(cs2.aposteriori_covariance(),
                           cs.aposteriori_covariance());
  BOOST_CHECK_MATRIX_CLOSE(cs2.averaging_kernel(), cs.averaging_kernel());
  BOOST_CHECK_EQUAL(cs2.number_iteration(), cs.number_iteration());
  BOOST_CHECK_EQUAL(cs2.gamma_last_step(), cs.gamma_last_step());
}

BOOST_AUTO_TEST_CASE(save_test_data)
{
  // save_test_data writes the state at the first iteration, which
  // test_do_inversion reads back to repeat the first step.
  std::string fname = "connor_solver_save_test_data.txt";
  ConnorSolver cs(boost::make_shared<LinearCost>(),
                  connor_conv(3, 1e-6, 10, 4, 1.0));
  cs.save_test_data(fname);
  Array<double, 1> xa, ig(2);
  Array<double, 2> sa;
  linear_apriori(xa, sa);
  ig = xa;
  BOOST_CHECK(cs.solve(ig, xa, sa));
  ConnorSolver cs2(boost::make_shared<LinearCost>(),
                   connor_conv(3, 1e-6, 10, 4, 1.0));
  Array<double, 1> dx;
  Array<double, 2> ktk;
  cs2.test_do_inversion(fname, dx, ktk);
  // The first step from the a priori goes to the solution.
  Array<double, 1> dxexpect(2);
  dxexpect = 0.5916849548890516 - 0.5, 1.976956839795172 - 1.5;
  BOOST_CHECK_MATRIX_CLOSE_TOL(dx, dxexpect, 1e-9);
  Array<double, 2> ktkexpect(2, 2);
  ktkexpect = 6.25, 7.25, 7.25, 17.25;
  BOOST_CHECK_MATRIX_CLOSE_TOL(ktk, ktkexpect, 1e-9);
  std::remove(fname.c_str());
}

// Origin: bug hunt round 1, bug list row 330
BOOST_AUTO_TEST_CASE(save_test_data_decimal_comma)
{
  // The state is saved the same whatever the program's locale is, so that
  // another program can read it
  std::string fname = "connor_solver_save_test_data_comma.txt";
  ConnorSolver cs(boost::make_shared<LinearCost>(),
                  connor_conv(3, 1e-6, 10, 4, 1.0));
  cs.save_test_data(fname);
  Array<double, 1> xa, ig(2);
  Array<double, 2> sa;
  linear_apriori(xa, sa);
  ig = xa;
  {
    const DecimalCommaLocale comma;
    BOOST_CHECK(cs.solve(ig, xa, sa));
  }
  ConnorSolver cs2(boost::make_shared<LinearCost>(),
                   connor_conv(3, 1e-6, 10, 4, 1.0));
  Array<double, 1> dx;
  Array<double, 2> ktk;
  cs2.test_do_inversion(fname, dx, ktk);
  Array<double, 1> dxexpect(2);
  dxexpect = 0.5916849548890516 - 0.5, 1.976956839795172 - 1.5;
  BOOST_CHECK_MATRIX_CLOSE_TOL(dx, dxexpect, 1e-9);
  std::remove(fname.c_str());
}

BOOST_AUTO_TEST_SUITE_END()
