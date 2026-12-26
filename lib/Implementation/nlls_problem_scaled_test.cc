#include "nlls_problem_scaled.h"
#include "bard_nlls_problem.h"
#include "snapshot_test_support.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(nlls_problem_scaled, GlobalFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(residual_jacobian)
{
  boost::shared_ptr<BardNLLSProblem> p = boost::make_shared<BardNLLSProblem>();
  Array<double, 1> s(3);
  s = 2.0, 0.5, 4.0;
  NLLSProblemScaled sp(s, p);
  BOOST_CHECK(sp.nlls_problem() == p);
  BOOST_CHECK_EQUAL(sp.residual_size(), 15);
  BOOST_CHECK_EQUAL(sp.expected_parameter_size(), 3);
  BOOST_CHECK_EQUAL(sp.print_to_string(), "NLLSProblemScaled");
  Array<double, 1> x(3);
  x = 1.0, 1.5, 2.0;
  sp.parameters(sp.scale_parameters(x));
  BOOST_CHECK_MATRIX_CLOSE(sp.unscale_parameters(sp.parameters()), x);
  Array<double, 1> res(sp.residual());
  Array<double, 2> jac(sp.jacobian());
  // The residual is the unscaled problem's, the Jacobian has its columns
  // multiplied by the scale
  BardNLLSProblem ref;
  BOOST_CHECK_MATRIX_CLOSE(res, ref.residual_x(x));
  Array<double, 2> jref(ref.jacobian_x(x));
  for(int j = 0; j < 3; ++j) {
    Array<double, 1> col(jac(Range::all(), j).copy());
    Array<double, 1> cref(jref(Range::all(), j) * s(j));
    BOOST_CHECK_MATRIX_CLOSE(col, cref);
  }
  REFRACTOR_CHECK_SNAPSHOT("residual", res);
  REFRACTOR_CHECK_SNAPSHOT("jacobian", jac);
  // A zero scale leaves that parameter as it is
  Array<double, 1> s0(3);
  s0 = 2.0, 0.0, 4.0;
  NLLSProblemScaled sp0(s0, p);
  Array<double, 1> e1(3), e2(3);
  e1 = 0.5, 1.5, 0.5;
  e2 = 2.0, 1.5, 8.0;
  BOOST_CHECK_MATRIX_CLOSE(sp0.scale_parameters(x), e1);
  BOOST_CHECK_MATRIX_CLOSE(sp0.unscale_parameters(x), e2);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(size_check)
{
  boost::shared_ptr<BardNLLSProblem> p = boost::make_shared<BardNLLSProblem>();
  Array<double, 1> s(2);
  s = 1.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      NLLSProblemScaled(s, p),
      "Parameter size 3 Parameter space scaling diagonal matrix size 2");
}

BOOST_AUTO_TEST_SUITE_END()
