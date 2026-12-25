#include "stokes_coefficient_fraction.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(stokes_coefficient_fraction, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  StateVector sv;
  Array<double, 2> coeff(3, 4);
  coeff = 
    1, 2, 3, 4,
    5, 6, 7, 8,
    9, 10, 11, 12;
  Array<double, 1> f(3);
  f = 0.1, 0.2, 0.3;
  StokesCoefficientFraction s(coeff, f);
  Array<double, 2> coeff_expect(3, 4);
  coeff_expect = 
    1, (1-2 * 0.1) *2, (1-2 * 0.1) *3, 4,
    5, (1-2 * 0.2) *6, (1-2 * 0.2) *7, 8,
    9, (1-2 * 0.3) *10, (1-2 * 0.3) *11, 12;
  BOOST_CHECK_MATRIX_CLOSE(s.stokes_coefficient().value(), coeff_expect);
  sv.add_observer(s);
  Array<double, 1> x(3);
  x = 0.4, 0.5, 0.6;
  sv.update_state(x);
  coeff_expect = 
    1, (1-2 * 0.4) *2, (1-2 * 0.4) *3, 4,
    5, (1-2 * 0.5) *6, (1-2 * 0.5) *7, 8,
    9, (1-2 * 0.6) *10, (1-2 * 0.6) *11, 12;
  BOOST_CHECK_MATRIX_CLOSE(s.stokes_coefficient().value(), coeff_expect);
}

// Origin: plan FT9 step 4f, bug list row 139
BOOST_AUTO_TEST_CASE(too_few_columns)
{
  // Columns 1 and 2 (Q and U) are scaled, so there have to be 3
  Array<double, 2> coeff(3, 2);
  coeff = 1, 2, 3, 4, 5, 6;
  Array<double, 1> f(3);
  f = 0.1, 0.2, 0.3;
  BOOST_CHECK_EXCEPTION(StokesCoefficientFraction s(coeff, f), Exception,
                          MessageContains("Stokes_coeff_parallel has 2 columns, it needs at least 3"));
}

// Origin: bug 82. An object read back computed into an empty array.
BOOST_AUTO_TEST_CASE(coefficient_after_round_trip)
{
  if(!have_serialize_supported())
    return;
  Array<double, 2> coeff(2, 4);
  coeff = 1, 2, 3, 4,
          5, 6, 7, 8;
  Array<double, 1> f(2);
  f = 0.1, 0.2;
  boost::shared_ptr<StokesCoefficientFraction>
    s(new StokesCoefficientFraction(coeff, f));
  boost::shared_ptr<StokesCoefficientFraction> sr =
    serialize_read_string<StokesCoefficientFraction>(serialize_write_string(s));
  BOOST_CHECK_MATRIX_CLOSE(sr->stokes_coefficient().value(),
                           s->stokes_coefficient().value());
}

BOOST_AUTO_TEST_SUITE_END()

