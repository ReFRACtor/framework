#include "fm_nlls_problem.h"
#include "unit_test_support.h"
using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(fm_nlls_problem, GlobalFixture)

// Origin: plan FT9 step 4f, bug list row 140
BOOST_AUTO_TEST_CASE(size_mismatch_message)
{
  // The sizes are checked before the forward model or state vector is
  // used, so none is needed here.
  boost::shared_ptr<ForwardModel> fm;
  boost::shared_ptr<StateVector> sv;
  Array<double, 1> rad(3), unc(2), xa(2);
  rad = 1;
  unc = 1;
  xa = 0;
  Array<double, 2> cov(2, 2);
  cov = 1, 0, 0, 1;
  BOOST_CHECK_EXCEPTION(FmNLLSProblem p(fm, sv, rad, unc, xa, cov), Exception,
                          MessageContains("Rad has 3 values and Rad_uncer 2"));
  Array<double, 1> unc3(3);
  unc3 = 1;
  Array<double, 2> cov3(3, 2);
  cov3 = 1;
  BOOST_CHECK_EXCEPTION(FmNLLSProblem p(fm, sv, rad, unc3, xa, cov3), Exception,
                          MessageContains("Apriori_cov is 3 x 2 and X_apriori has 2 values"));
}

BOOST_AUTO_TEST_SUITE_END()
