#include "initial_guess_value.h"
#include "unit_test_support.h"
#include "fp_exception.h"
#include <sstream>

using namespace FullPhysics;
using namespace blitz;
BOOST_FIXTURE_TEST_SUITE(initial_guess_value, GlobalFixture)
BOOST_AUTO_TEST_CASE(basic)
{
  boost::shared_ptr<InitialGuessValue> ig(new InitialGuessValue());
  Array<double, 1> v(2);
  v = 1, 2;
  Array<double, 2> m(2,2);
  m = 1, 2, 3, 4;
  ig->apriori(v);
  ig->apriori_covariance(m);
  BOOST_CHECK_MATRIX_CLOSE(ig->apriori(), v);
  BOOST_CHECK_MATRIX_CLOSE(ig->initial_guess(), v);
  BOOST_CHECK_MATRIX_CLOSE(ig->apriori_covariance(), m);
  boost::shared_ptr<InitialGuessValue> ig2(new InitialGuessValue());
  Array<double, 1> v2(3);
  v2 = 1, 2, 3;
  Array<double, 2> m2(3,3);
  m2 = 1, 2, 3, 
    4, 5, 6,
    7, 8, 9;
  ig2->apriori(v2);
  ig2->apriori_covariance(m2);
  CompositeInitialGuess ci;
  ci.add_builder(ig);
  ci.add_builder(ig2);
  blitz::Array<double, 1> expect(5);
  blitz::Array<double, 2> expect2(5,5);
  expect = 1,2,1,2,3;
  BOOST_CHECK_EQUAL(ci.number_element(), 5);
  BOOST_CHECK_MATRIX_CLOSE(ci.initial_guess(), expect);
  BOOST_CHECK_MATRIX_CLOSE(ci.apriori(), expect);
  expect2 = 
    1, 2, 0, 0, 0,
    3, 4, 0, 0, 0,
    0, 0, 1, 2, 3,
    0, 0, 4, 5, 6,
    0, 0, 7, 8, 9;
  BOOST_CHECK_MATRIX_CLOSE(ci.apriori_covariance(), expect2);
  v = 4, 5;
  ig->initial_guess(v);
  BOOST_CHECK_MATRIX_CLOSE(ci.apriori(), expect);
  expect = 4, 5, 1, 2, 3;
  BOOST_CHECK_MATRIX_CLOSE(ci.initial_guess(), expect);
}

// Origin: plan FT4, triage D4. The subset setters, the size checks of
// the build functions, an empty value, print and serialization.
BOOST_AUTO_TEST_CASE(subset)
{
  InitialGuessValue ig;
  Array<bool, 1> flag(4);
  flag = true, false, true, true;
  Array<double, 1> v(4);
  v = 1, 2, 3, 4;
  ig.apriori_subset(flag, v);
  Array<double, 1> expect(3);
  expect = 1, 3, 4;
  BOOST_CHECK_MATRIX_CLOSE(ig.apriori(), expect);
  // No initial guess set: it is the a priori
  BOOST_CHECK_MATRIX_CLOSE(ig.initial_guess(), expect);
  v = 10, 20, 30, 40;
  ig.initial_guess_subset(flag, v);
  expect = 10, 30, 40;
  BOOST_CHECK_MATRIX_CLOSE(ig.initial_guess(), expect);
  Array<double, 2> m(4, 4);
  for(int i = 0; i < 4; ++i)
    for(int j = 0; j < 4; ++j)
      m(i, j) = 10 * i + j;
  ig.apriori_covariance_subset(flag, m);
  Array<double, 2> mexpect(3, 3);
  mexpect = 0, 2, 3,
            20, 22, 23,
            30, 32, 33;
  BOOST_CHECK_MATRIX_CLOSE(ig.apriori_covariance(), mexpect);
  BOOST_CHECK_EQUAL(ig.number_element(), 3);

  Array<double, 1> v3(3);
  v3 = 0;
  Array<double, 2> m34(3, 4);
  m34 = 0;
  BOOST_CHECK_THROW(ig.apriori_subset(flag, v3), Exception);
  BOOST_CHECK_THROW(ig.initial_guess_subset(flag, v3), Exception);
  BOOST_CHECK_THROW(ig.apriori_covariance_subset(flag, m34), Exception);
}

BOOST_AUTO_TEST_CASE(build_checks)
{
  boost::shared_ptr<InitialGuessValue> ig(new InitialGuessValue());
  // Empty: adds nothing
  CompositeInitialGuess c0;
  c0.add_builder(ig);
  BOOST_CHECK_EQUAL(c0.number_element(), 0);
  BOOST_CHECK_EQUAL(c0.initial_guess().rows(), 0);
  BOOST_CHECK_EQUAL(c0.apriori_covariance().rows(), 0);

  Array<double, 1> v(2), v3(3);
  v = 1, 2;
  v3 = 1, 2, 3;
  ig->apriori(v);
  // The covariance isn't the a priori's size
  Array<double, 2> m(3, 3);
  m = 0;
  ig->apriori_covariance(m);
  BOOST_CHECK_THROW(c0.apriori_covariance(), Exception);
  // Nor the initial guess
  ig->initial_guess(v3);
  BOOST_CHECK_THROW(c0.initial_guess(), Exception);
  // The a priori alone is fine
  BOOST_CHECK_MATRIX_CLOSE(c0.apriori(), v);

  // The setters copy
  Array<double, 1> w(2);
  w = 5, 6;
  ig->apriori(w);
  w = 0;
  BOOST_CHECK_EQUAL(ig->apriori()(1), 6);
}

BOOST_AUTO_TEST_CASE(print_and_serialize)
{
  boost::shared_ptr<InitialGuessValue> ig(new InitialGuessValue());
  Array<double, 1> v(2), g(2);
  v = 1, 2;
  g = 3, 4;
  Array<double, 2> m(2, 2);
  m = 1, 0, 0, 2;
  ig->apriori(v);
  ig->initial_guess(g);
  ig->apriori_covariance(m);
  std::ostringstream os;
  os << *ig;
  BOOST_CHECK(os.str().find("InitialGuessValue") != std::string::npos);
  BOOST_CHECK(os.str().find("Apriori") != std::string::npos);
  BOOST_CHECK(os.str().find("Covariance") != std::string::npos);
  if(!have_serialize_supported())
    return;
  boost::shared_ptr<CompositeInitialGuess> c(new CompositeInitialGuess);
  c->add_builder(ig);
  std::string d = serialize_write_string(c);
  boost::shared_ptr<CompositeInitialGuess> cr =
    serialize_read_string<CompositeInitialGuess>(d);
  BOOST_CHECK_MATRIX_CLOSE(cr->apriori(), v);
  BOOST_CHECK_MATRIX_CLOSE(cr->initial_guess(), g);
  BOOST_CHECK_MATRIX_CLOSE(cr->apriori_covariance(), m);
}

BOOST_AUTO_TEST_SUITE_END()
