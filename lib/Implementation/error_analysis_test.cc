#include "error_analysis.h"
#include "absorber_absco.h"
#include "unit_test_support.h"
#include "max_a_posteriori_standard.h"
#include "model_measure_test_double.h"
#include "serialized_configuration_fixture.h"
#include "snapshot_test_support.h"
#include "max_a_posteriori.h"

using namespace FullPhysics;
using namespace blitz;
namespace {
// A MaxAPosteriori with a fixed linear model, for the constructor of
// ErrorAnalysis that takes one.
class LinearMap : public MaxAPosteriori {
public:
  LinearMap(const Array<double, 1>& Msrmnt, const Array<double, 1>& Cov,
            const Array<double, 1>& Apriori,
            const Array<double, 2>& Apriori_cov)
    : ModelMeasure(Msrmnt, Cov), MaxAPosteriori(Apriori, Apriori_cov)
  {
  }
  ~LinearMap() override = default;
  int expected_parameter_size() const override { return 2; }
  void model_eval() override
  {
    M.resize(3);
    M = parameters()(0), parameters()(1), parameters()(0) + parameters()(1);
  }
  void jacobian_eval() override
  {
    K.resize(3, 2);
    K = 1, 0, 0, 1, 1, 1;
  }
};
}

BOOST_FIXTURE_TEST_SUITE(error_analysis, LambertianConfigurationFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(max_a_posteriori_constructor)
{
  // The covariances come from the MaxAPosteriori when there is no solver
  Array<double, 1> msr(3), cov(3), apriori(2);
  Array<double, 2> apriori_cov(2, 2);
  msr = 1, 2, 3;
  cov = 1, 1, 1;
  apriori = 0.5, 1.5;
  apriori_cov = 2, 0, 0, 3;
  boost::shared_ptr<MaxAPosteriori> map =
      boost::make_shared<LinearMap>(msr, cov, apriori, apriori_cov);
  Array<double, 1> x(2);
  x = 1, 2;
  map->parameters(x);
  ErrorAnalysis ea(map, config_atmosphere, config_forward_model,
                   config_observation);
  BOOST_CHECK_MATRIX_CLOSE(ea.apriori_covariance(), apriori_cov);
  BOOST_CHECK_MATRIX_CLOSE(ea.aposteriori_covariance(),
                           map->a_posteriori_covariance());
  REFRACTOR_CHECK_SNAPSHOT_TOL("map_aposteriori_covariance",
                               ea.aposteriori_covariance(), 1e-8);
}

// Every value of a MaxAPosteriori's analysis on a problem small enough to
// check by hand: three samples, two parameters, one band.
// Origin: F1 step 2c (only the ConnorSolver's analysis was checked)
BOOST_AUTO_TEST_CASE(max_a_posteriori_values)
{
  Array<double, 2> a(3, 2), sa(2, 2);
  Array<double, 1> b(3), q(3), wn(3), y(3), unc(3), xa(2), x(2);
  a = 1, 0, 0, 2, 1, 1;
  b = 0;
  q = 0;
  wn = 13000, 13001, 13002;
  y = 0.5, 4.5, 2;
  unc = 0.5, 1, 2;
  xa = 0.5, 1.5;
  sa = 4, 0, 0, 5;
  x = 1, 2;
  auto state = boost::make_shared<TestModelState>(2);
  auto sv = boost::make_shared<StateVector>();
  sv->add_observer(*state);
  auto fm = boost::make_shared<TestLinearForwardModel>(state, a, b, q, wn);
  auto obs = boost::make_shared<TestObservation>(y, unc, wn);
  auto map = boost::make_shared<MaxAPosterioriStandard>(fm, obs, sv, xa, sa);
  map->parameters(x);
  ErrorAnalysis ea(map, config_atmosphere, fm, obs);
  BOOST_CHECK_EQUAL(ea.print_to_string(), "ErrorAnalysis");
  BOOST_CHECK_EQUAL(ea.num_channels(), 1);
  Array<double, 1> model(3), res(3);
  model = 1, 4, 3;
  res = 0.5, -0.5, 1;
  BOOST_CHECK_MATRIX_CLOSE(ea.residual(), res);
  BOOST_CHECK_MATRIX_CLOSE(ea.modeled_radiance(), model);
  // The mean of the (up to 10) largest radiances; the noise needs 10
  BOOST_CHECK_CLOSE(ea.signal_level(0), 7.0 / 3, 1e-10);
  BOOST_CHECK_EQUAL(ea.noise_level(0), 0);
  BOOST_CHECK_CLOSE(ea.residual_sum_sq(0), 1.5, 1e-10);
  BOOST_CHECK_CLOSE(ea.residual_mean_sq(0), sqrt(0.5), 1e-10);
  BOOST_CHECK_CLOSE(ea.relative_residual_mean_sq(0), sqrt(0.5) * 3 / 7, 1e-10);
  BOOST_CHECK_CLOSE(ea.reduced_chisq(0), (1 + 0.25 + 0.25) / 3, 1e-10);
  // K^T Se^-1 K = (4.25, 0.25; 0.25, 4.25), plus Sa^-1 = (0.25, 0.2)
  const double p00 = 4.5, p11 = 4.45, p01 = 0.25, det = p00 * p11 - p01 * p01;
  Array<double, 2> post(2, 2);
  post = p11 / det, -p01 / det, -p01 / det, p00 / det;
  BOOST_CHECK_MATRIX_CLOSE_TOL(ea.aposteriori_covariance(), post, 1e-12);
  BOOST_CHECK_MATRIX_CLOSE(ea.apriori_covariance(), sa);
  // The averaging kernel is 1 - S Sa^-1
  BOOST_CHECK_CLOSE(ea.degrees_of_freedom(),
                    2 - post(0, 0) * 0.25 - post(1, 1) * 0.2, 1e-9);
}

// Origin: F1 step 5, bug 234
BOOST_AUTO_TEST_CASE(signal_level_reversed)
{
  // More samples than the 10 that are averaged, stored backwards
  Array<double, 2> a(12, 2), sa(2, 2);
  Array<double, 1> b(12), q(12), wn(12), y(12), unc(12), xa(2);
  a = 1;
  b = 0;
  q = 0;
  wn = 13000 + tensor::i;
  y = 1 + tensor::i;
  unc = 1;
  xa = 1;
  sa = 1, 0, 0, 1;
  auto state = boost::make_shared<TestModelState>(2);
  auto sv = boost::make_shared<StateVector>();
  sv->add_observer(*state);
  auto fm = boost::make_shared<TestLinearForwardModel>(state, a, b, q, wn);
  auto obs = boost::make_shared<TestObservation>(
      Array<double, 1>(y.reverse(firstDim)), unc, wn);
  auto map = boost::make_shared<MaxAPosterioriStandard>(fm, obs, sv, xa, sa);
  ErrorAnalysis ea(map, config_atmosphere, fm, obs);
  BOOST_CHECK_CLOSE(ea.signal_level(0), 7.5, 1e-10); // mean of 3 to 12
}

BOOST_AUTO_TEST_SUITE_END()
