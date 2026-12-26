#include "composite_initial_guess.h"
#include "observer_count_test_support.h"
#include "unit_test_support.h"
#include <sstream>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(composite_initial_guess, GlobalFixture)

class InitialGuessBuilderTest : public InitialGuessBuilder {
public:
  InitialGuessBuilderTest(int start, int num) : s(start), n(num) {}
  ~InitialGuessBuilderTest() override = default;
  int number_element() const override { return n; }
  void build_initial_value(blitz::Array<double, 1>& v, int index) const override
  {
    for(int i = 0; i < n; ++i)
      v(index + i) = s + i;
  }
  void build_apriori(blitz::Array<double, 1>& v, int index) const override
  {
    for(int i = 0; i < n; ++i)
      v(index + i) = s + 2 * i;
  }
  void build_apriori_covariance(blitz::Array<double, 2>& m,
                                int index) const override
  {
    for(int i = 0; i < n; ++i)
      m(index + i, index + i) = s + i;
  }
private:
  int s, n;
};
BOOST_AUTO_TEST_CASE(basic)
{
  CompositeInitialGuess ci;
  boost::shared_ptr<InitialGuessBuilder> i1(new InitialGuessBuilderTest(0, 3));
  boost::shared_ptr<InitialGuessBuilder> i2(new InitialGuessBuilderTest(7, 4));
  ci.add_builder(i1);
  ci.add_builder(i2);
  blitz::Array<double, 1> expect(7);
  blitz::Array<double, 2> expect2(7, 7);
  expect = 0, 1, 2, 7, 8, 9, 10;
  BOOST_CHECK_MATRIX_CLOSE(ci.initial_guess(), expect);
  expect = 0, 2, 4, 7, 9, 11, 13;
  BOOST_CHECK_MATRIX_CLOSE(ci.apriori(), expect);
  expect2 = 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0,
  0, 7, 0, 0, 0, 0, 0, 0, 0, 8, 0, 0, 0, 0, 0, 0, 0, 9, 0, 0, 0, 0, 0, 0, 0, 10;
  BOOST_CHECK_MATRIX_CLOSE(ci.apriori_covariance(), expect2);
  ci.remove_builder(i1);
  expect.resize(4);
  expect2.resize(4, 4);
  expect = 7, 8, 9, 10;
  BOOST_CHECK_MATRIX_CLOSE(ci.initial_guess(), expect);
  expect = 7, 9, 11, 13;
  BOOST_CHECK_MATRIX_CLOSE(ci.apriori(), expect);
  expect2 = 7, 0, 0, 0, 0, 8, 0, 0, 0, 0, 9, 0, 0, 0, 0, 10;
  BOOST_CHECK_MATRIX_CLOSE(ci.apriori_covariance(), expect2);
}

// Origin: plan FT4, triage D4. A composite nested in another (a
// CompositeInitialGuess is also a builder), a builder with no element,
// attach_notify, print.
namespace {
class NotifiedBuilder : public InitialGuessBuilderTest {
public:
  NotifiedBuilder(int start, int num) : InitialGuessBuilderTest(start, num) {}
  void attach_notify(CompositeInitialGuess& Comp_ig) override
  {
    attached_to = &Comp_ig;
  }
  CompositeInitialGuess* attached_to = nullptr;
};
}

BOOST_AUTO_TEST_CASE(nested)
{
  boost::shared_ptr<CompositeInitialGuess> inner(new CompositeInitialGuess);
  boost::shared_ptr<NotifiedBuilder> i1(new NotifiedBuilder(0, 2));
  boost::shared_ptr<InitialGuessBuilder> i0(
      new InitialGuessBuilderTest(100, 0));
  inner->add_builder(i1);
  inner->add_builder(i0);
  BOOST_CHECK(i1->attached_to == inner.get());
  CompositeInitialGuess outer;
  boost::shared_ptr<InitialGuessBuilder> i2(new InitialGuessBuilderTest(7, 1));
  outer.add_builder(i2);
  outer.add_builder(inner);
  boost::shared_ptr<CompositeInitialGuess> empty(new CompositeInitialGuess);
  outer.add_builder(empty);
  BOOST_CHECK_EQUAL(outer.number_element(), 3);
  blitz::Array<double, 1> expect(3);
  expect = 7, 0, 1;
  BOOST_CHECK_MATRIX_CLOSE(outer.initial_guess(), expect);
  expect = 7, 0, 2;
  BOOST_CHECK_MATRIX_CLOSE(outer.apriori(), expect);
  blitz::Array<double, 2> expect2(3, 3);
  expect2 = 7, 0, 0, 0, 0, 0, 0, 0, 1;
  BOOST_CHECK_MATRIX_CLOSE(outer.apriori_covariance(), expect2);
  std::ostringstream os;
  outer.print(os);
  BOOST_CHECK_EQUAL(os.str(), "Composite Initial Guess");
  BOOST_CHECK_EQUAL(base_print<InitialGuess>(outer), "InitialGuess");
  std::ostringstream os2;
  os2 << *i2;
  BOOST_CHECK_EQUAL(os2.str(), "InitialGuessBuilder");
}

BOOST_AUTO_TEST_SUITE_END()
