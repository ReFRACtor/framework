#include "meyer_ml_problem.h"
#include "snapshot_test_support.h"
#include "unit_test_support.h"
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(model_measure_meyer, GlobalFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(model_jacobian)
{
  Array<double, 1> meas(16), cov(16);
  meas = 1.0;
  cov = 1.0;
  MeyerMLProblem ml(meas, cov);
  BOOST_CHECK_EQUAL(ml.expected_parameter_size(), 3);
  BOOST_CHECK_EQUAL(ml.print_to_string(), "MeyerMLProblem");
  // The class's own print is hidden by the problem's, call it by name
  std::ostringstream os;
  ml.ModelMeasureMeyer::print(os);
  BOOST_CHECK_EQUAL(os.str(), "ModelMeasureMeyer");
  Array<double, 1> x(3);
  x = 0.02, 4000.0, 250.0;
  Array<double, 1> m;
  Array<double, 2> k;
  // The combined evaluation gives what the separate ones do
  ml.model_jacobian_x(x, m, k);
  BOOST_CHECK_EQUAL(m.rows(), 16);
  BOOST_CHECK_EQUAL(k.rows(), 16);
  BOOST_CHECK_EQUAL(k.cols(), 3);
  MeyerMLProblem ml2(meas, cov);
  BOOST_CHECK_MATRIX_CLOSE(m, ml2.model_x(x));
  BOOST_CHECK_MATRIX_CLOSE(k, ml2.jacobian_x(x));
  REFRACTOR_CHECK_SNAPSHOT("model", m);
  REFRACTOR_CHECK_SNAPSHOT("jacobian", k);
}

BOOST_AUTO_TEST_SUITE_END()
