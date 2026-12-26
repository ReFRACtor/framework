#include "stokes_coefficient_fraction.h"
#include "unit_test_support.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(stokes_coefficient_fraction, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  StateVector sv;
  Array<double, 2> coeff(3, 4);
  coeff = 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12;
  Array<double, 1> f(3);
  f = 0.1, 0.2, 0.3;
  StokesCoefficientFraction s(coeff, f);
  Array<double, 2> coeff_expect(3, 4);
  coeff_expect = 1, (1 - 2 * 0.1) * 2, (1 - 2 * 0.1) * 3, 4, 5,
  (1 - 2 * 0.2) * 6, (1 - 2 * 0.2) * 7, 8, 9, (1 - 2 * 0.3) * 10,
  (1 - 2 * 0.3) * 11, 12;
  BOOST_CHECK_MATRIX_CLOSE(s.stokes_coefficient().value(), coeff_expect);
  sv.add_observer(s);
  Array<double, 1> x(3);
  x = 0.4, 0.5, 0.6;
  sv.update_state(x);
  coeff_expect = 1, (1 - 2 * 0.4) * 2, (1 - 2 * 0.4) * 3, 4, 5,
  (1 - 2 * 0.5) * 6, (1 - 2 * 0.5) * 7, 8, 9, (1 - 2 * 0.6) * 10,
  (1 - 2 * 0.6) * 11, 12;
  BOOST_CHECK_MATRIX_CLOSE(s.stokes_coefficient().value(), coeff_expect);
}

// Origin: plan FT4, triage A13. The identifier, the state vector names,
// the uncertainty of the fraction, and the Jacobian of the coefficients
// with respect to it.
BOOST_AUTO_TEST_CASE(names_and_uncertainty)
{
  Array<double, 2> coeff(2, 4);
  coeff = 1, 2, 3, 4, 5, 6, 7, 8;
  Array<double, 1> f(2);
  f = 0.1, 0.2;
  StokesCoefficientFraction s(coeff, f);
  BOOST_CHECK_EQUAL(s.sub_state_identifier(), "parallel_polarization_fraction");
  // Not attached: no uncertainty
  BOOST_CHECK_EQUAL(s.f_uncertainty(1), 0);
  StateVector sv;
  sv.add_observer(s);
  Array<double, 2> cov(2, 2);
  cov = 0.04, 0, 0, 0.09;
  sv.update_state(f, cov);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0), "Parallel Polarization Band 1");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(1), "Parallel Polarization Band 2");
  BOOST_CHECK_CLOSE(s.f_uncertainty(0), 0.2, 1e-10);
  BOOST_CHECK_CLOSE(s.f_uncertainty(1), 0.3, 1e-10);
  // d coeff(1, 1) / d f(1) = -2 * 6; band 0 doesn't depend on f(1)
  ArrayAd<double, 2> sc = s.stokes_coefficient();
  BOOST_CHECK_CLOSE(sc.jacobian()(1, 1, 1), -12.0, 1e-10);
  BOOST_CHECK_CLOSE(sc.jacobian()(1, 2, 1), -14.0, 1e-10);
  BOOST_CHECK_EQUAL(sc.jacobian()(0, 1, 1), 0);
  BOOST_CHECK_EQUAL(sc.jacobian()(1, 0, 1), 0);
}

// Origin: plan FT9 step 4f, bug list row 139
BOOST_AUTO_TEST_CASE(too_few_columns)
{
  // Columns 1 and 2 (Q and U) are scaled, so there have to be 3
  Array<double, 2> coeff(3, 2);
  coeff = 1, 2, 3, 4, 5, 6;
  Array<double, 1> f(3);
  f = 0.1, 0.2, 0.3;
  CHECK_THROW_EXCEPTION_CONTAINS(
      StokesCoefficientFraction s(coeff, f),
      "Stokes_coeff_parallel has 2 columns, it needs at least 3");
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(serialize_write)
{
  // Only the writing: reading it back is bug 82 (the round trip of
  // serialize_all)
  Array<double, 2> coeff(2, 4);
  coeff = 1, 2, 3, 4, 5, 6, 7, 8;
  Array<double, 1> f(2);
  f = 0.1, 0.2;
  boost::shared_ptr<StokesCoefficientFraction> sp =
      boost::make_shared<StokesCoefficientFraction>(coeff, f);
  BOOST_CHECK(serialize_write_string(sp).size() > 0);
  StokesCoefficientFraction& s = *sp;
  BOOST_CHECK_EQUAL(s.state_vector_name_i(0), "Parallel Polarization Band 1");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(row_check)
{
  Array<double, 2> coeff(3, 4);
  coeff = 1;
  Array<double, 1> f(2);
  f = 0.1, 0.2;
  CHECK_THROW_EXCEPTION_CONTAINS(StokesCoefficientFraction s(coeff, f),
                                 "Stokes_coeff_parallel and Coeff need to have "
                                 "the same number of rows, they have 3 and 2");
}

BOOST_AUTO_TEST_SUITE_END()
