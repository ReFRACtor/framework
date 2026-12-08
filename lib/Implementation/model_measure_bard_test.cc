#include "bard_ml_problem.h"
#include "snapshot_test_support.h"
#include "unit_test_support.h"
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(model_measure_bard, GlobalFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(model_jacobian)
{
  Array<double, 1> meas(15), cov(15);
  meas = 1.0;
  cov = 1.0;
  BardMLProblem ml(meas, cov);
  BOOST_CHECK_EQUAL(ml.expected_parameter_size(), 3);
  BOOST_CHECK_EQUAL(ml.print_to_string(), "BardMLProblem");
  // The class's own print is hidden by the problem's, call it by name
  std::ostringstream os;
  ml.ModelMeasureBard::print(os);
  BOOST_CHECK_EQUAL(os.str(), "ModelMeasureBard");
  Array<double, 1> x(3);
  x = 1.0, 1.0, 1.0;
  Array<double, 1> m;
  Array<double, 2> k;
  // The combined evaluation gives what the separate ones do
  ml.model_jacobian_x(x, m, k);
  BOOST_CHECK_EQUAL(m.rows(), 15);
  BOOST_CHECK_EQUAL(k.rows(), 15);
  BOOST_CHECK_EQUAL(k.cols(), 3);
  BardMLProblem ml2(meas, cov);
  BOOST_CHECK_MATRIX_CLOSE(m, ml2.model_x(x));
  BOOST_CHECK_MATRIX_CLOSE(k, ml2.jacobian_x(x));
  REFRACTOR_CHECK_SNAPSHOT("model", m);
  REFRACTOR_CHECK_SNAPSHOT("jacobian", k);
}

BOOST_AUTO_TEST_SUITE_END()
