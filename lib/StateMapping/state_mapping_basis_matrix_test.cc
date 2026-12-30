#include "state_mapping_basis_matrix.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(state_mapping_basis_matrix, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  blitz::Array<double, 2> basis_matrix(3, 2);
  basis_matrix = 1., 0., 0.5, 0.5, 0, 1;
  StateMappingBasisMatrix m(basis_matrix);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.basis_matrix(), basis_matrix, 1e-7);
  blitz::Array<double, 2> inv_expt(2, 3);
  inv_expt = 5.0 / 6, 1.0 / 3, -1.0 / 6, -1.0 / 6, 1.0 / 3, 5.0 / 6;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.inverse_basis_matrix(), inv_expt, 1e-7);
  blitz::Array<double, 1> ret_grid(2);
  ret_grid = 1, 2;
  blitz::Array<double, 1> map_expect(3);
  map_expect = 1, 1.5, 2;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.mapped_state(ret_grid).value(), map_expect,
                               1e-7);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.retrieval_state(map_expect).value(), ret_grid,
                               1e-7);
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(explicit_inverse)
{
  blitz::Array<double, 2> basis_matrix(3, 2);
  basis_matrix = 1., 0., 0.5, 0.5, 0, 1;
  blitz::Array<double, 2> inv(2, 3);
  inv = 1, 0, 0, 0, 0, 1;
  StateMappingBasisMatrix m(basis_matrix, inv);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.basis_matrix(), basis_matrix, 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.inverse_basis_matrix(), inv, 1e-12);
}

// Origin: plan FT9 step 4f, bug list row 134
BOOST_AUTO_TEST_CASE(explicit_inverse_wrong_shape)
{
  // The inverse of a 3 x 2 basis is 2 x 3
  blitz::Array<double, 2> basis_matrix(3, 2);
  basis_matrix = 1., 0., 0.5, 0.5, 0, 1;
  blitz::Array<double, 2> inv(3, 2);
  inv = 1, 0, 0, 0, 0, 1;
  CHECK_THROW_EXCEPTION_CONTAINS(
      StateMappingBasisMatrix m(basis_matrix, inv),
      "Inverse_basis_matrix is 3 x 2, but needs to be 2 x 3");
}

BOOST_AUTO_TEST_CASE(serialize)
{
  blitz::Array<double, 2> basis_matrix(3, 2);
  basis_matrix = 1., 0., 0.5, 0.5, 0, 1;
  blitz::Array<double, 2> inv_expt(2, 3);
  inv_expt = 5.0 / 6, 1.0 / 3, -1.0 / 6, -1.0 / 6, 1.0 / 3, 5.0 / 6;
  auto m = boost::make_shared<StateMappingBasisMatrix>(basis_matrix);
  std::string d = serialize_write_string(m);
  if(false)
    std::cerr << d;
  auto mr = serialize_read_string<StateMappingBasisMatrix>(d);
  BOOST_CHECK_MATRIX_CLOSE_TOL(mr->basis_matrix(), basis_matrix, 1e-7);
  BOOST_CHECK_MATRIX_CLOSE_TOL(mr->inverse_basis_matrix(), inv_expt, 1e-7);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(size_checks)
{
  blitz::Array<double, 2> empty(0, 2);
  blitz::Array<double, 2> inv(2, 3);
  inv = 1, 0, 0, 0, 0, 1;
  CHECK_THROW_EXCEPTION_CONTAINS(StateMappingBasisMatrix m(empty),
                                 "Basis matrix is size 0");
  CHECK_THROW_EXCEPTION_CONTAINS(StateMappingBasisMatrix m(empty, inv),
                                 "Basis matrix is size 0");
  blitz::Array<double, 2> basis_matrix(3, 2);
  basis_matrix = 1., 0., 0.5, 0.5, 0, 1;
  StateMappingBasisMatrix m(basis_matrix);
  // The retrieval values have a value for each column of the basis matrix
  ArrayAd<double, 1> three(3, 0), two(2, 0);
  three.value() = 1.0;
  two.value() = 1.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      m.mapped_state(three),
      "retrieval_values size needs to match basis matrix cols");
  // And the full values one for each of its rows
  CHECK_THROW_EXCEPTION_CONTAINS(
      m.retrieval_state(two),
      "initial_values size needs to match inverse basis matrix cols");
}

// Origin: FD2 (DR22)
BOOST_AUTO_TEST_CASE(retrieval_size)
{
  blitz::Array<double, 2> basis_matrix(3, 2);
  basis_matrix = 1., 0., 0.5, 0.5, 0, 1;
  StateMappingBasisMatrix m(basis_matrix);
  BOOST_CHECK_EQUAL(m.retrieval_size(3), 2);
  CHECK_THROW_EXCEPTION_CONTAINS(m.retrieval_size(2), "has 3 values, not 2");
}

BOOST_AUTO_TEST_SUITE_END()
