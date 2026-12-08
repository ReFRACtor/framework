#include "stokes_coefficient_constant.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(stokes_coefficient_constant, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  StateVector sv;
  Array<double, 2> coeff(3, 4);
  coeff = 
    1, 2, 3, 4,
    5, 6, 7, 8,
    9, 10, 11, 12;
  StokesCoefficientConstant s(coeff);
  BOOST_CHECK_MATRIX_CLOSE(s.stokes_coefficient().value(), coeff);
  sv.add_observer(s);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(set_coefficient)
{
  Array<double, 2> coeff(3, 4), coeff2(3, 4);
  coeff = 1;
  coeff2 = 2;
  StokesCoefficientConstant s(coeff);
  s.set_stokes_coefficient(coeff2);
  BOOST_CHECK_MATRIX_CLOSE(s.stokes_coefficient().value(), coeff2);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(set_coefficient_size)
{
  Array<double, 2> coeff(3, 4), bad_rows(2, 4), bad_cols(3, 3);
  coeff = 1;
  bad_rows = 2;
  bad_cols = 2;
  StokesCoefficientConstant s(coeff);
  // Both dimensions are checked, and the coefficients are left alone
  CHECK_THROW_EXCEPTION_CONTAINS(s.set_stokes_coefficient(bad_rows),
                                 "Stokes_coeff is not the expected size");
  CHECK_THROW_EXCEPTION_CONTAINS(s.set_stokes_coefficient(bad_cols),
                                 "Stokes_coeff is not the expected size");
  BOOST_CHECK_MATRIX_CLOSE(s.stokes_coefficient().value(), coeff);
}

BOOST_AUTO_TEST_SUITE_END()

