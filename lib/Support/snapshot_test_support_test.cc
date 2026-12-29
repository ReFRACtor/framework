#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include <limits>
#include <sstream>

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

// A Jacobian's small columns are compared to the same relative tolerance as
// its largest, and a column that was zero must stay zero.
// Origin: review pass 1, T1
BOOST_AUTO_TEST_CASE(scale_per_column)
{
  // The columns of a radiance Jacobian: the albedo, an aerosol, the CO2
  // (none in this band) and the surface pressure
  Array<double, 2> a(2, 4);
  a = 1.5e25, 2e19, 0, -8e13, -3e25, 1e18, 0, 2e13;
  REFRACTOR_CHECK_SNAPSHOT("jacobian", a);
  check_snapshot_ad("ad", ArrayAd<double, 1>(a(Range::all(), 0), a), 1e-10,
                    rt_jacobian_tol);
  REFRACTOR_SKIP_UNLESS(!SnapshotDetail::update_mode(),
                        "REFRACTOR_UPDATE_SNAPSHOTS is set: the checks write");
  Array<double, 2> b(a.copy());
  b(Range::all(), 3) *= -1;
  BOOST_CHECK(!check_snapshot("jacobian", b, 1e-8));
  b = a;
  b(1, 1) *= 1.01;
  BOOST_CHECK(!check_snapshot("jacobian", b, 1e-8));
  b = a;
  b(0, 2) = 1e-3;
  BOOST_CHECK(!check_snapshot("jacobian", b, 1e-8));
  // Within the tolerance of its column's largest element
  b = a;
  b(1, 1) += 1e19 * 1e-8;
  BOOST_CHECK(check_snapshot("jacobian", b, 1e-8));
}

// The scale the caller gives, for a rank 1 array and a covariance.
// Origin: review pass 1, V1(T)
BOOST_AUTO_TEST_CASE(scale_argument)
{
  // A state vector: CO2, the surface pressure, an element that is only
  // rounding noise; and the covariance of the first two
  Array<double, 1> x(3), sigma(3);
  x = 4e-4, 96000.0, 5.8e-20;
  sigma = 1.5e-6, 400.0, 0.1;
  Array<double, 2> c(2, 2);
  c = 2.25e-12, 3e-4, 3e-4, 1.6e5;
  REFRACTOR_CHECK_SNAPSHOT_SCALE("state", x, 1e-6, sigma);
  REFRACTOR_CHECK_SNAPSHOT_SCALE("covariance", c, 1e-6, covariance_scale(c));
  REFRACTOR_SKIP_UNLESS(!SnapshotDetail::update_mode(),
                        "REFRACTOR_UPDATE_SNAPSHOTS is set: the checks write");
  Array<double, 1> y(x.copy());
  y(0) = 0;
  BOOST_CHECK(check_snapshot("state", y, 1e-6)); // why the scale is needed
  BOOST_CHECK(!check_snapshot("state", y, 1e-6, sigma));
  y = x;
  y(2) = -3e-18;
  BOOST_CHECK(check_snapshot("state", y, 1e-6, sigma));
  Array<double, 2> d(c.copy());
  d(0, 0) *= 1.001;
  BOOST_CHECK(!check_snapshot("covariance", d, 1e-6, covariance_scale(d)));
  d = c;
  d(0, 1) *= 1.001;
  BOOST_CHECK(!check_snapshot("covariance", d, 1e-6, covariance_scale(d)));
  // A scale that would make the check meaningless is refused
  Array<double, 1> bad(2);
  bad = 1;
  BOOST_CHECK(!check_snapshot("state", x, 1e-6, bad));
  sigma(1) = std::numeric_limits<double>::infinity();
  BOOST_CHECK(!check_snapshot("state", x, 1e-6, sigma));
}

// A gradient has no rows to take a column's scale from: each element is
// compared with itself.
// Origin: review pass 1, T1
BOOST_AUTO_TEST_CASE(gradient_elements)
{
  Array<double, 1> g(3);
  g = 2e3, 0, -4e-9;
  check_snapshot_ad("ad", AutoDerivative<double>(1.5, g));
  REFRACTOR_SKIP_UNLESS(!SnapshotDetail::update_mode(),
                        "REFRACTOR_UPDATE_SNAPSHOTS is set: the checks write");
  g(2) = 4e-9;
  BOOST_CHECK(check_snapshot("ad_gradient", g)); // rank 1, one scale
  BOOST_CHECK(!check_snapshot("ad_gradient", g, 1e-10, abs(g)));
}

// A file that lost lines, has too many, or has a line that isn't a number
// fails, whatever the value.
// Origin: review pass 1, T4
BOOST_AUTO_TEST_CASE(damaged_file)
{
  auto result = [](const std::string& Content) {
    std::istringstream in(Content);
    SnapshotDetail::Snapshot s;
    std::string err;
    return SnapshotDetail::parse(in, "x.txt", s, err) ? std::string("ok") : err;
  };
  BOOST_CHECK_EQUAL(result("shape 2 2\n1\n2\nnan\n-inf\n"), "ok");
  BOOST_CHECK_EQUAL(result("shape\n1.5\n"), "ok");
  BOOST_CHECK_EQUAL(result("shape 0 3\n"), "ok");
  BOOST_CHECK(result("shape 2 2\n").contains("has 0 values"));
  BOOST_CHECK(result("shape 2 2\n1\n2\n3\n").contains("has 3 values"));
  BOOST_CHECK(result("shape 2\n1\n2\n3\n").contains("has 3 values"));
  BOOST_CHECK(result("shape 2\n1\n6oops\n").contains("6oops"));
  BOOST_CHECK(result("shape 2\n1\n<<<<<<< HEAD\n").contains("<<<<<<<"));
  BOOST_CHECK(result("shape 2 x\n1\n2\n").contains("bad shape"));
  BOOST_CHECK(result("shape -1\n1\n").contains("bad shape"));
}

BOOST_AUTO_TEST_SUITE_END()
