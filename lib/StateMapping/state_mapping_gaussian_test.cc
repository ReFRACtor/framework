#include "state_mapping_gaussian.h"
#include "pressure_sigma.h"
#include "state_vector.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(state_mapping_gaussian, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(accessors)
{
  Array<double, 1> a(3), b(3);
  a = 0;
  b = 0.1, 0.5, 1.0;
  boost::shared_ptr<Pressure> press(new PressureSigma(a, b, 1000.0));
  StateMappingGaussian m(press, true, 1e-7);
  BOOST_CHECK_EQUAL(m.min_desired(), 1e-7);
  BOOST_CHECK(m.pressure() == press);
  BOOST_CHECK(m.is_linear_total());
  BOOST_CHECK_EQUAL(m.name(), "gaussian_linear");
  StateMappingGaussian mlog(press, false);
  BOOST_CHECK_EQUAL(mlog.min_desired(), 1e-9);
  BOOST_CHECK_EQUAL(mlog.name(), "gaussian_log");
}

// Origin: F0 step 9a, bug 217. The mapped state was sized for the
// derivatives of the coefficients alone, so a pressure with derivatives
// (attached to a state vector) and coefficients without (an aerosol not
// retrieved) threw "Size of gradient in AutoDerivative doesn't match".
BOOST_AUTO_TEST_CASE(pressure_with_derivatives)
{
  Array<double, 1> a(3), b(3);
  a = 0;
  b = 0.1, 0.5, 1.0;
  boost::shared_ptr<PressureSigma> press(new PressureSigma(a, b, 1000.0));
  StateMappingGaussian m(press, true);
  ArrayAd<double, 1> coeff(3, 0);
  coeff.value() = 0.1, 0.5, 0.2;
  Array<double, 1> expect = m.mapped_state(coeff).value().copy();
  StateVector sv;
  sv.add_observer(*press);
  Array<double, 1> x(1);
  x = 1000.0;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(press->surface_pressure().value.number_variable(), 1);
  ArrayAd<double, 1> res = m.mapped_state(coeff);
  BOOST_CHECK_EQUAL(res.number_variable(), 1);
  BOOST_CHECK_MATRIX_CLOSE(res.value(), expect);
  // Both with derivatives (a retrieval), as before
  ArrayAd<double, 1> coeff1(3, 1);
  coeff1.value() = coeff.value();
  coeff1.jacobian() = 0;
  coeff1.jacobian()(0, 0) = 1;
  res.reference(m.mapped_state(coeff1));
  BOOST_CHECK_EQUAL(res.number_variable(), 1);
  BOOST_CHECK_MATRIX_CLOSE(res.value(), expect);
}

// Origin: review pass 1, S16. One coefficient gave a profile made of what was
// in memory, a fourth was ignored.
BOOST_AUTO_TEST_CASE(number_of_coefficients)
{
  Array<double, 1> a(3), b(3);
  a = 0;
  b = 0.1, 0.5, 1.0;
  boost::shared_ptr<PressureSigma> press(new PressureSigma(a, b, 1000.0));
  StateMappingGaussian m(press, true);
  for(int n : {0, 1, 2, 4, 6}) {
    ArrayAd<double, 1> c(n, 0);
    c.value() = 0.1;
    CHECK_THROW_EXCEPTION_CONTAINS(m.mapped_state(c),
                                   "3, 5, 7 ... coefficients, not");
  }
  for(int n : {3, 5}) {
    ArrayAd<double, 1> c(n, 0);
    c.value() = 0.1;
    BOOST_CHECK_CLOSE(m.total_optical_depth(m.mapped_state(c)).value(), 0.1,
                      1e-8);
  }
}

BOOST_AUTO_TEST_SUITE_END()
