#include "state_mapping_at_indexes.h"

#include "unit_test_support.h"
#include "state_mapping_fixture.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(state_mapping_at_indexes, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  Array<int, 1> retrieval_indexes(5);
  retrieval_indexes = 1, 3, 5, 7, 9;

  ArrayAd<double, 1> initial_state(10, 0);
  initial_state.value() = 10, 11, 12, 13, 14, 15, 16, 17, 18, 19;

  boost::shared_ptr<StateMappingAtIndexes> at_indexes =
      boost::make_shared<StateMappingAtIndexes>(retrieval_indexes);

  Array<double, 1> subset_expt(5);
  subset_expt = 11, 13, 15, 17, 19;

  ArrayAd<double, 1> subset_calc = at_indexes->retrieval_state(initial_state);

  BOOST_CHECK_MATRIX_CLOSE_TOL(subset_calc.value(), subset_expt, 1e-10);

  subset_calc.value() += 10;

  ArrayAd<double, 1> mapped_calc = at_indexes->mapped_state(subset_calc);

  Array<double, 1> mapped_expt(10);
  mapped_expt = 10, 21, 12, 23, 14, 25, 16, 27, 18, 29;

  BOOST_CHECK_MATRIX_CLOSE_TOL(mapped_calc.value(), mapped_expt, 1e-10);

  // Check serialization if supported

  std::string serial_str = serialize_write_string(at_indexes);

  boost::shared_ptr<StateMappingAtIndexes> map_indexes_restore =
      serialize_read_string<StateMappingAtIndexes>(serial_str);

  // Full state should have been stored with the retrieval indexes
  ArrayAd<double, 1> mapped_calc_serial =
      map_indexes_restore->mapped_state(subset_calc);

  BOOST_CHECK_MATRIX_CLOSE_TOL(mapped_calc_serial.value(), mapped_expt, 1e-10);
}

// Changed F0 step 9, bug 8: the flags array had 5 elements for the 10
// values given it (a heap overflow in Blitz's list initializer), so the
// test checked only the first two indexes
BOOST_AUTO_TEST_CASE(flags)
{
  Array<bool, 1> retrieval_flags(10);
  retrieval_flags = false, true, false, true, false, true, false, true, false,
  true;

  ArrayAd<double, 1> initial_state(10, 0);
  initial_state.value() = 10, 11, 12, 13, 14, 15, 16, 17, 18, 19;

  boost::shared_ptr<StateMappingAtIndexes> at_indexes =
      boost::make_shared<StateMappingAtIndexes>(retrieval_flags);

  Array<double, 1> subset_expt(5);
  subset_expt = 11, 13, 15, 17, 19;

  ArrayAd<double, 1> subset_calc = at_indexes->retrieval_state(initial_state);

  BOOST_CHECK_MATRIX_CLOSE_TOL(subset_calc.value(), subset_expt, 1e-10);
}

// Origin: plan FT9 step 4f, bug list row 132
BOOST_AUTO_TEST_CASE(bad_size_leaves_state)
{
  Array<int, 1> retrieval_indexes(5);
  retrieval_indexes = 1, 3, 5, 7, 9;
  StateMappingAtIndexes m(retrieval_indexes);
  ArrayAd<double, 1> initial_state(10, 0);
  initial_state.value() = 10, 11, 12, 13, 14, 15, 16, 17, 18, 19;
  ArrayAd<double, 1> subset = m.retrieval_state(initial_state);

  // A full state too short for the indexes is refused, and the
  // mapping keeps the full state it had.
  ArrayAd<double, 1> short_state(5, 0);
  short_state.value() = 0, 1, 2, 3, 4;
  CHECK_THROW_EXCEPTION_CONTAINS(m.retrieval_state(short_state),
                                 "out of bounds for initial values of size: 5");
  Array<double, 1> mapped_expt(10);
  mapped_expt = 10, 11, 12, 13, 14, 15, 16, 17, 18, 19;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.mapped_state(subset).value(), mapped_expt,
                               1e-10);

  // The retrieval values have to be one per index
  ArrayAd<double, 1> wrong(4, 0);
  wrong.value() = 1, 2, 3, 4;
  CHECK_THROW_EXCEPTION_CONTAINS(
      m.mapped_state(wrong), "has 4 values, but there are 5 retrieval indexes");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(full_state_not_set)
{
  // The full state comes with the first retrieval_state call
  Array<int, 1> retrieval_indexes(2);
  retrieval_indexes = 1, 3;
  StateMappingAtIndexes m(retrieval_indexes);
  ArrayAd<double, 1> values(2, 0);
  values.value() = 1.0, 2.0;
  CHECK_THROW_EXCEPTION_CONTAINS(m.mapped_state(values),
                                 "Full state has not yet been intialized.");
}

// Origin: FD2 (DR22). The result was the mapping's own full state, which the
// next call changed.
BOOST_AUTO_TEST_CASE(mapped_state_is_a_copy)
{
  Array<int, 1> ind(2);
  ind = 0, 2;
  StateMappingAtIndexes m(ind);
  ArrayAd<double, 1> full(3, 0), z(2, 0);
  full.value() = 1, 2, 3;
  m.retrieval_state(full);
  z.value() = 10, 30;
  ArrayAd<double, 1> first = m.mapped_state(z);
  z.value() = 100, 300;
  ArrayAd<double, 1> second = m.mapped_state(z);
  Array<double, 1> first_expt(3), second_expt(3);
  first_expt = 10, 2, 30;
  second_expt = 100, 2, 300;
  BOOST_CHECK_MATRIX_CLOSE(first.value(), first_expt);
  BOOST_CHECK_MATRIX_CLOSE(second.value(), second_expt);
  // Nor does a change of the result change the mapping
  second.value() = -1;
  BOOST_CHECK_MATRIX_CLOSE(m.mapped_state(z).value(), second_expt);
}

// Origin: FD2 (DR22)
BOOST_AUTO_TEST_CASE(retrieval_size_keeps_state)
{
  Array<int, 1> ind(2);
  ind = 0, 2;
  StateMappingAtIndexes m(ind);
  ArrayAd<double, 1> full(3, 0), z(2, 0);
  full.value() = 1, 2, 3;
  z.value() = 10, 30;
  m.retrieval_state(full);
  BOOST_CHECK_EQUAL(m.retrieval_size(3), 2);
  BOOST_CHECK_EQUAL(m.retrieval_size(7), 2);
  BOOST_CHECK_THROW(m.retrieval_size(2), Exception);
  Array<double, 1> expt(3);
  expt = 10, 2, 30;
  BOOST_CHECK_MATRIX_CLOSE(m.mapped_state(z).value(), expt);
}

BOOST_AUTO_TEST_SUITE_END()
