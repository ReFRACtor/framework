#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include <limits>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(snapshot_test_support, GlobalFixture)

// Origin: plan FT9 step 2. The committed snapshot of a fixed array, a
// scalar, a string, an expression and an ArrayAd compares equal, and
// within the tolerance when perturbed slightly.
BOOST_AUTO_TEST_CASE(matches)
{
  Array<double, 2> a(2, 3);
  a = 1, 2, 3, 4, 5, 6.5e-3;
  REFRACTOR_CHECK_SNAPSHOT("array", a);
  REFRACTOR_CHECK_SNAPSHOT("scalar", 3.25);
  REFRACTOR_CHECK_SNAPSHOT("text", std::string("line one\nline two\n"));
  REFRACTOR_CHECK_SNAPSHOT("expression", a * 2.0);
  Array<double, 1> v(2);
  v = 1, 2;
  Array<double, 2> j(2, 3);
  j = 0.5;
  check_snapshot_ad("array_ad", ArrayAd<double, 1>(v, j));
  if(!SnapshotDetail::update_mode()) {
    Array<double, 2> b(a.copy());
    b(1, 1) *= (1 + 1e-12);
    REFRACTOR_CHECK_SNAPSHOT("array", b);
  }
}

// Origin: plan FT9 step 2. A changed value, a changed shape, a changed
// string, NaN where a number was, and a missing file all fail.
BOOST_AUTO_TEST_CASE(detects_changes)
{
  REFRACTOR_SKIP_UNLESS(!SnapshotDetail::update_mode(),
                        "REFRACTOR_UPDATE_SNAPSHOTS is set: the checks write");
  using SnapshotDetail::compare;
  using SnapshotDetail::make;
  Array<double, 2> a(2, 3);
  a = 1, 2, 3, 4, 5, 6.5e-3;
  Array<double, 2> b(a.copy());
  b(0, 2) += 1e-6;
  BOOST_CHECK(!compare("snapshot_test_support/matches/array", make(b), 1e-10));
  BOOST_CHECK(compare("snapshot_test_support/matches/array", make(b), 1e-6));
  Array<double, 2> c(3, 2);
  c = 1, 2, 3, 4, 5, 6.5e-3;
  BOOST_CHECK(!compare("snapshot_test_support/matches/array", make(c), 1e-10));
  b = a;
  b(1, 0) = std::numeric_limits<double>::quiet_NaN();
  BOOST_CHECK(!compare("snapshot_test_support/matches/array", make(b), 1e-10));
  BOOST_CHECK(!compare("snapshot_test_support/matches/text",
                       make(std::string("line one\n")), 1e-10));
  BOOST_CHECK(!compare("no_such_snapshot", make(1.0), 1e-10));
  BOOST_CHECK(!compare("snapshot_test_support/matches/text", make(1.0), 1e-10));
}

BOOST_AUTO_TEST_SUITE_END()
