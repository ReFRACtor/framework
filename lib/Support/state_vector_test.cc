// Origin: plan FT4, triage A12 (the file was left out of TEST_SOURCES in 833e695f)
#include "state_vector.h"
#include "sub_state_vector_observer.h"
#include "fp_exception.h"
#include "unit_test_support.h"
#include "fp_serialize_support.h"
#include "expected_failure_support.h"
#include "pressure_sigma.h"
#include <iostream>
#include <sstream>
#include <locale>
using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(state_vector, GlobalFixture)

class StateVectorTest : public SubStateVectorObserver {
public:
  explicit StateVectorTest(int Size = 3) : SubStateVectorObserver(Size) {}
  void
  update_sub_state(const ArrayAd<double, 1>& Sv_sub,
                   [[maybe_unused]] const blitz::Array<double, 2>& Cov) override
  {
    x.reference(Sv_sub.value());
  }
  // Pure virtual since the file was last built
  ArrayAd<double, 1> sub_state_vector_values() const override { return sv_sub; }
  blitz::Array<double, 1> x;
  virtual void print(std::ostream& Os) const { Os << "StateVectorTest"; }
};

// Removes itself from the state vector when asked for its names.
class SelfRemovingNameObserver : public StateVectorObserver {
public:
  SelfRemovingNameObserver() = default;
  void state_vector_name(
      const StateVector& Sv,
      [[maybe_unused]] blitz::Array<std::string, 1>& Sv_name) const override
  {
    ++n;
    const_cast<StateVector&>(Sv).remove_observer(
        const_cast<SelfRemovingNameObserver&>(*this));
  }
  virtual void print(std::ostream& Os) const
  {
    Os << "SelfRemovingNameObserver";
  }
  mutable int n{0};
};

BOOST_AUTO_TEST_CASE(basic)
{
  StateVector sv;
  StateVectorTest t1;
  sv.add_observer(t1);
  StateVectorTest t2;
  sv.add_observer(t2);
  blitz::Array<double, 1> x(6);
  x = 1, 2, 3, 4, 5, 6;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0), "State vector 1");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(1), "State vector 2");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(2), "State vector 3");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(3), "State vector 4");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(4), "State vector 5");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(5), "State vector 6");
  blitz::Array<double, 1> xexpect(3);
  xexpect = 1, 2, 3;
  BOOST_CHECK_MATRIX_CLOSE(t1.x, xexpect);
  xexpect = 4, 5, 6;
  BOOST_CHECK_MATRIX_CLOSE(t2.x, xexpect);
  BOOST_CHECK_MATRIX_CLOSE(sv.state(), x);
}

BOOST_AUTO_TEST_CASE(bad_data)
{
  StateVector sv;
  StateVectorTest t1;
  sv.add_observer(t1);
  StateVectorTest t2;
  sv.add_observer(t2);
  blitz::Array<double, 1> xbad(5);
  BOOST_CHECK_THROW(sv.update_state(xbad), Exception);
  blitz::Array<double, 1> x(7);
  x = 1, 2, 3, 4, 5, 6, 7;
  sv.update_state(x);
}

// A state that isn't finite is refused before anything changes: the state
// vector and every observer keep what they had.
// Origin: bug 102, triage T20
BOOST_AUTO_TEST_CASE(not_finite)
{
  StateVector sv;
  StateVectorTest t1, t2;
  sv.add_observer(t1);
  sv.add_observer(t2);
  Array<double, 1> x(6), bad(6);
  Array<double, 2> cov(6, 6), bad_cov(6, 6);
  x = 1, 2, 3, 4, 5, 6;
  cov = 0;
  for(int i = 0; i < 6; ++i)
    cov(i, i) = i + 1;
  sv.update_state(x, cov);
  auto unchanged = [&] {
    BOOST_CHECK_MATRIX_CLOSE(sv.state(), x);
    BOOST_CHECK_MATRIX_CLOSE(sv.state_covariance(), cov);
    BOOST_CHECK_MATRIX_CLOSE(t1.x, x(Range(0, 2)));
    BOOST_CHECK_MATRIX_CLOSE(t2.x, x(Range(3, 5)));
  };
  for(double v : {std::numeric_limits<double>::quiet_NaN(),
                  std::numeric_limits<double>::infinity()}) {
    bad = 10, 20, 30, 40, v, 60;
    std::string msg =
        "the new value of element 4 (" + sv.state_vector_name()(4) + ") is ";
    CHECK_THROW_EXCEPTION_CONTAINS(sv.update_state(bad), msg);
    unchanged();
    CHECK_THROW_EXCEPTION_CONTAINS(sv.update_state(bad, cov), msg);
    unchanged();
    ArrayAd<double, 1> bad_ad(bad);
    CHECK_THROW_EXCEPTION_CONTAINS(sv.update_state(bad_ad, cov), msg);
    unchanged();
    bad_cov = cov;
    bad_cov(1, 1) = v;
    bad = 10, 20, 30, 40, 50, 60;
    CHECK_THROW_EXCEPTION_CONTAINS(sv.update_state(bad, bad_cov),
                                   "the new variance of element 1 (");
    unchanged();
  }
}

// Origin: plan FT4, FT4's general list (Observer and StateVector, the
// C++ side; python/tests/observer_test.py has the Python side). The
// covariance, the Jacobian of the state, the claimed size and names.
BOOST_AUTO_TEST_CASE(covariance_and_jacobian)
{
  StateVector sv;
  StateVectorTest t1;
  sv.add_observer(t1);
  BOOST_CHECK_EQUAL(sv.observer_claimed_size(), 3);
  BOOST_CHECK_EQUAL(t1.state_vector_start_index(), 0);
  BOOST_CHECK_EQUAL(t1.sub_vector_size(), 3);
  blitz::Array<double, 1> x(3);
  x = 1, 2, 3;
  // No covariance given: identity, and the Jacobian is the identity
  sv.update_state(x);
  blitz::Array<double, 2> ident(3, 3);
  ident = 1, 0, 0, 0, 1, 0, 0, 0, 1;
  BOOST_CHECK_MATRIX_CLOSE(sv.state_covariance(), ident);
  BOOST_CHECK_MATRIX_CLOSE(sv.state_with_derivative().jacobian(), ident);
  // A covariance given is copied, and kept by a later update without one
  blitz::Array<double, 2> cov(3, 3);
  cov = 4, 1, 0, 1, 5, 0, 0, 0, 6;
  sv.update_state(x, cov);
  cov(0, 0) = 99;
  BOOST_CHECK_EQUAL(sv.state_covariance()(0, 0), 4);
  sv.update_state(x);
  BOOST_CHECK_EQUAL(sv.state_covariance()(1, 1), 5);
  // The wrong size
  blitz::Array<double, 2> cov2(2, 2);
  cov2 = 1;
  BOOST_CHECK_THROW(sv.update_state(x, cov2), Exception);
  ArrayAd<double, 1> xad(3, 2);
  xad.value() = 7, 8, 9;
  xad.jacobian() = 1, 0, 0, 1, 1, 1;
  BOOST_CHECK_THROW(sv.update_state(xad, cov2), Exception);
  // An ArrayAd state keeps its Jacobian, copied
  sv.update_state(xad, ident);
  xad.jacobian()(2, 0) = 50;
  BOOST_CHECK_EQUAL(sv.state_with_derivative().number_variable(), 2);
  BOOST_CHECK_EQUAL(sv.state_with_derivative().jacobian()(2, 0), 1);
  BOOST_CHECK_EQUAL(t1.x(2), 9);
}

BOOST_AUTO_TEST_CASE(names_and_print)
{
  StateVector sv;
  StateVectorTest t1;
  sv.add_observer(t1);
  // Names before any state: as many as the observers claim
  BOOST_CHECK_EQUAL(sv.state_vector_name().rows(), 3);
  sv.default_state_vector_name({"first", "second"});
  BOOST_CHECK_EQUAL(sv.default_state_vector_name().size(), 2u);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0), "first");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(1), "second");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(2), "State vector 3");
  blitz::Array<double, 1> x(4);
  x = 1.5, 2, 3, 4;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(sv.state_vector_name().rows(), 4);
  std::ostringstream os;
  os << sv;
  BOOST_CHECK(os.str().contains("1.5  first"));
  BOOST_CHECK(os.str().contains("State vector 4"));
}

// Detaching: by default the observer gets an empty state; with
// Keep_state_when_removed it keeps its state (refractor-muses reattaches
// to the next step's state vector).
BOOST_AUTO_TEST_CASE(remove_observer)
{
  blitz::Array<double, 1> x(3);
  x = 1, 2, 3;
  {
    StateVector sv;
    StateVectorTest t1;
    sv.add_observer(t1);
    sv.update_state(x);
    sv.remove_observer(t1);
    BOOST_CHECK_EQUAL(t1.x.rows(), 0);
    BOOST_CHECK_EQUAL(t1.state_vector_start_index(), -1);
    // Updates no longer reach it
    sv.update_state(x);
    BOOST_CHECK_EQUAL(t1.x.rows(), 0);
  }
  {
    StateVector sv;
    StateVectorTest t1;
    sv.add_observer(t1);
    sv.update_state(x);
    sv.remove_observer(t1, true);
    BOOST_CHECK_EQUAL(t1.x.rows(), 3);
    BOOST_CHECK_EQUAL(t1.x(2), 3);
    // Not the derivatives, which are with respect to sv
    BOOST_CHECK(t1.sub_state_vector_values().is_constant());
    // ... and attaches to another state vector
    StateVector sv2;
    sv2.add_observer(t1);
    blitz::Array<double, 1> y(3);
    y = 4, 5, 6;
    sv2.update_state(y);
    BOOST_CHECK_EQUAL(t1.x(0), 4);
  }
  {
    StateVector sv;
    StateVectorTest t1, t2;
    sv.add_observer(t1);
    sv.add_observer(t2);
    blitz::Array<double, 1> x6(6);
    x6 = 1, 2, 3, 4, 5, 6;
    sv.update_state(x6);
    sv.clear_observers(true);
    BOOST_CHECK_EQUAL(t2.x(0), 4);
    sv.update_state(x6);
    sv.clear_observers();
  }
}

BOOST_AUTO_TEST_CASE(attach_errors)
{
  StateVector sv, sv2;
  StateVectorTest t1;
  sv.add_observer(t1);
  // One state vector only
  BOOST_CHECK_THROW(sv2.add_observer(t1), Exception);
  // Adding twice to the same one is ignored
  sv.add_observer(t1);
  BOOST_CHECK_EQUAL(sv.observer_claimed_size(), 3);
  // An observer that isn't attached can't be updated
  StateVectorTest t2;
  blitz::Array<double, 1> x(3);
  x = 1;
  StateVector sv3;
  sv3.update_state(x);
  BOOST_CHECK_THROW(t2.notify_update(sv3), Exception);
}

// Origin: FT4 part 2; F0 step 9, bug 123. A failed attach (notify_add
// throws: a SubStateVectorObserver attached to a second state vector)
// left the observer in the second state vector's list, whose updates
// then overwrote its state.
BOOST_AUTO_TEST_CASE(failed_attach_leaves_observer)
{
  StateVector sv, sv2;
  StateVectorTest t1;
  sv.add_observer(t1);
  blitz::Array<double, 1> x(3);
  x = 1, 2, 3;
  sv.update_state(x);
  BOOST_CHECK_THROW(sv2.add_observer(t1), Exception);
  blitz::Array<double, 1> y(3);
  y = 7, 8, 9;
  sv2.update_state(y);
  BOOST_CHECK_EQUAL(t1.x(0), 1);
}

// Origin: F0 step 9, bug 111 (a sibling): state_vector_name() walked the
// observer list while an observer could remove itself from it.
BOOST_AUTO_TEST_CASE(observer_removes_itself_in_state_vector_name)
{
  StateVector sv;
  SelfRemovingNameObserver o1, o2;
  sv.add_observer(o1);
  sv.add_observer(o2);
  sv.state_vector_name();
  sv.state_vector_name();
  BOOST_CHECK_EQUAL(o1.n, 1);
  BOOST_CHECK_EQUAL(o2.n, 1);
}

// Origin: review pass 1, S6. An observer of another state vector was
// detached from it.
BOOST_AUTO_TEST_CASE(remove_observer_of_another)
{
  Array<double, 1> a(2), b(2), x(1);
  a = 0, 0;
  b = 0.1, 1;
  PressureSigma p(a, b, 1e5);
  StateVector sv1, sv2;
  sv1.add_observer(p);
  sv2.remove_observer(p);
  BOOST_CHECK_EQUAL(p.state_vector_start_index(), 0);
  sv2.remove_observer(p, true);
  BOOST_CHECK_EQUAL(p.state_vector_start_index(), 0);
  x = 9e4;
  sv1.update_state(x);
  BOOST_CHECK_EQUAL(p.surface_pressure().value.value(), 9e4);
  sv1.remove_observer(p);
  BOOST_CHECK_EQUAL(p.state_vector_start_index(), -1);
}

// Origin: FD1 (DR21). attach puts an object at a given start, whatever the
// order, and gives it the state there is.
BOOST_AUTO_TEST_CASE(attach_at_start)
{
  Array<double, 1> a(2), b(2), x(5);
  a = 0, 0;
  b = 0.1, 1;
  PressureSigma p(a, b, 1e5);
  StateVectorTest t;
  StateVector sv;
  x = 1, 2, 3, 9e4, 5;
  sv.observer_claimed_size(5);
  sv.update_state(x);
  sv.attach(p, 3);
  sv.attach(t, 0);
  BOOST_CHECK_EQUAL(p.state_vector_start_index(), 3);
  BOOST_CHECK_EQUAL(t.state_vector_start_index(), 0);
  // The size is still ours to say, element 4 is used by nothing
  BOOST_CHECK_EQUAL(sv.observer_claimed_size(), 5);
  // The state and its derivatives came with attach
  BOOST_CHECK_EQUAL(p.surface_pressure().value.value(), 9e4);
  BOOST_REQUIRE_EQUAL(p.surface_pressure().value.number_variable(), 5);
  BOOST_CHECK_EQUAL(p.surface_pressure().value.gradient()(3), 1);
  BOOST_CHECK_EQUAL(p.surface_pressure().value.gradient()(0), 0);
  BOOST_CHECK_EQUAL(t.x(2), 3);

  // The same place again is ignored, another one is an error
  sv.attach(t, 0);
  BOOST_CHECK_THROW(sv.attach(t, 1), Exception);
  BOOST_CHECK_EQUAL(t.state_vector_start_index(), 0);
  BOOST_CHECK_EQUAL(sv.observer_claimed_size(), 5);
  // Past the claimed size too, which stays
  // Origin: the review of Phase FD, 2026-12-29
  BOOST_CHECK_THROW(sv.attach(t, 100), Exception);
  BOOST_CHECK_EQUAL(sv.observer_claimed_size(), 5);
  // An object without elements claims nothing, wherever it is put
  StateVectorTest none(0);
  sv.attach(none, 100);
  BOOST_CHECK_EQUAL(sv.observer_claimed_size(), 5);
  BOOST_CHECK_NO_THROW(sv.update_state(x));
  BOOST_CHECK_EQUAL(sv.state_vector_name().rows(), 5);
  StateVectorTest t2;
  BOOST_CHECK_THROW(sv.attach(t2, -1), Exception);
  BOOST_CHECK_EQUAL(t2.state_vector_start_index(), -1);

  // Past the claimed size, and past the state: attached, not updated
  sv.attach(t2, 4);
  BOOST_CHECK_EQUAL(sv.observer_claimed_size(), 7);
  BOOST_CHECK_EQUAL(t2.x.rows(), 0);

  // Without a state nothing is updated
  StateVector sv2;
  StateVectorTest t3;
  sv2.attach(t3, 2);
  BOOST_CHECK_EQUAL(sv2.observer_claimed_size(), 5);
  BOOST_CHECK_EQUAL(t3.x.rows(), 0);
  // One attached to another state vector, as with add_observer
  BOOST_CHECK_THROW(sv2.attach(t, 0), Exception);
  BOOST_CHECK_EQUAL(sv2.observer_claimed_size(), 5);
}

// Origin: FD1 (DR21)
BOOST_AUTO_TEST_CASE(blocks)
{
  Array<double, 1> a(2), b(2);
  a = 0, 0;
  b = 0.1, 1;
  PressureSigma p(a, b, 1e5), p2(a, b, 1e5);
  StateVectorTest t;
  StateVector sv;
  BOOST_CHECK(sv.blocks().empty());
  sv.check_blocks();
  sv.attach(p, 3);
  sv.attach(t, 0);
  auto bl = sv.blocks();
  BOOST_REQUIRE_EQUAL(bl.size(), 2u);
  BOOST_CHECK_EQUAL(bl[0].name, "unknown/not_set");
  BOOST_CHECK_EQUAL(bl[0].start, 0);
  BOOST_CHECK_EQUAL(bl[0].length, 3);
  BOOST_CHECK_EQUAL(bl[1].name, "surface_pressure");
  BOOST_CHECK_EQUAL(bl[1].start, 3);
  BOOST_CHECK_EQUAL(bl[1].length, 1);
  sv.check_blocks();
  // Used twice, and not used
  sv.attach(p2, 1);
  BOOST_CHECK_EXCEPTION(sv.check_blocks(), Exception, [](const Exception& E) {
    return std::string(E.what()).contains("elements 1 to 1 are used by both "
                                          "unknown/not_set and "
                                          "surface_pressure");
  });
  sv.remove_observer(p2);
  sv.check_blocks();
  sv.observer_claimed_size(6);
  BOOST_CHECK_EXCEPTION(sv.check_blocks(), Exception, [](const Exception& E) {
    return std::string(E.what()).contains("elements 4 to 5 are used by no");
  });
  sv.observer_claimed_size(4);
  sv.remove_observer(t);
  BOOST_CHECK_THROW(sv.check_blocks(), Exception);
}

// Origin: FD1, review pass 1 (DC2). The objects before the one that didn't
// fit were updated.
BOOST_AUTO_TEST_CASE(too_short_state_changes_nothing)
{
  StateVector sv;
  StateVectorTest t1, t2;
  sv.add_observer(t1);
  sv.add_observer(t2);
  Array<double, 1> x(6), y(4);
  x = 1, 2, 3, 4, 5, 6;
  y = 7, 8, 9, 10;
  Array<double, 2> cov(4, 4);
  cov = 0;
  sv.update_state(x);
  BOOST_CHECK_THROW(sv.update_state(y), Exception);
  BOOST_CHECK_THROW(sv.update_state(y, cov), Exception);
  BOOST_CHECK_THROW(sv.update_state(ArrayAd<double, 1>(y), cov), Exception);
  BOOST_CHECK_EQUAL(sv.state().rows(), 6);
  BOOST_CHECK_EQUAL(t1.x(0), 1);
  // An object that is gone doesn't count, though the claimed size stays
  sv.remove_observer(t2);
  sv.update_state(y);
  BOOST_CHECK_EQUAL(t1.x(0), 7);
}

// Origin: FD1, review pass 1 (S5). Once asked to keep the state, a removal
// without the argument kept it too.
BOOST_AUTO_TEST_CASE(keep_state_for_one_removal)
{
  Array<double, 1> a(2), b(2), x(2);
  a = 0, 0;
  b = 0.1, 1;
  PressureSigma p1(a, b, 1e5), p2(a, b, 1e5);
  StateVector sv;
  sv.add_observer(p1);
  sv.add_observer(p2);
  x = 9e4, 8e4;
  sv.update_state(x);
  sv.remove_observer(p1, true);
  sv.remove_observer(p2);
  // p1 has its value and covariance, without derivatives of the old state
  BOOST_CHECK_EQUAL(p1.coefficient().value()(0), 9e4);
  BOOST_CHECK_EQUAL(p1.coefficient().number_variable(), 0);
  BOOST_CHECK_EQUAL(p1.statevector_covariance().rows(), 1);
  BOOST_CHECK_EQUAL(p2.statevector_covariance().rows(), 0);
}

// Each object had the whole state and covariance in its archive.
// Origin: phase FD, review pass 1 DC6
BOOST_AUTO_TEST_CASE(archive_has_own_part_only)
{
  if(!have_serialize_supported())
    return;
  Array<double, 1> ap(3), bp(3);
  ap = 0;
  bp = 0.1, 0.5, 1;
  auto size = [&](int N) {
    auto p = boost::make_shared<PressureSigma>(ap, bp, 1000);
    StateVector sv;
    sv.observer_claimed_size(N - 1);
    sv.add_observer(*p);
    Array<double, 1> x(N);
    x = 1;
    x(N - 1) = 950;
    Array<double, 2> cov(N, N);
    cov = 0.1;
    cov(N - 1, N - 1) = 4;
    sv.update_state(x, cov);
    auto r = serialize_read_string<PressureSigma>(serialize_write_string(p));
    BOOST_CHECK_EQUAL(r->surface_pressure().value.value(), 950);
    BOOST_CHECK_EQUAL(r->surface_pressure().value.gradient()(N - 1), 1);
    BOOST_CHECK_CLOSE(r->surface_pressure_uncertainty(), 2, 1e-12);
    // Without the state vector, whose size is quadratic
    sv.remove_observer(*p, true);
    return serialize_write_string(p).size();
  };
  const auto s10 = size(10), s200 = size(200);
  BOOST_CHECK_LT(s200, s10 + 2000);
}

// Origin: FD1, review pass 1 (S13). The names weren't in the archive.
BOOST_AUTO_TEST_CASE(names_serialized)
{
  if(!have_serialize_supported())
    return;
  auto sv = boost::make_shared<StateVector>();
  Array<double, 1> x(2);
  x = 1, 2;
  sv->update_state(x);
  sv->default_state_vector_name({"first", "second"});
  auto svr = serialize_read_string<StateVector>(serialize_write_string(sv));
  BOOST_CHECK_EQUAL(svr->state_vector_name()(1), "second");
  auto obs = boost::make_shared<StateVectorObserver>();
  obs->sv_name({"mine"});
  auto obsr =
      serialize_read_string<StateVectorObserver>(serialize_write_string(obs));
  BOOST_REQUIRE_EQUAL(obsr->sv_name().size(), 1u);
  BOOST_CHECK_EQUAL(obsr->sv_name()[0], "mine");
}

namespace {
struct ThousandsDot : std::numpunct<char> {
  char do_thousands_sep() const override { return '.'; }
  std::string do_grouping() const override { return "\3"; }
};
}

// Origin: review pass 1, S12
BOOST_AUTO_TEST_CASE(default_name_other_locale)
{
  StateVector sv;
  Array<double, 1> x(1200);
  x = 0;
  sv.update_state(x);
  const std::locale old =
      std::locale::global(std::locale(std::locale(), new ThousandsDot));
  std::string n = sv.state_vector_name()(1199);
  std::locale::global(old);
  BOOST_CHECK_EQUAL(n, "State vector 1200");
}

BOOST_AUTO_TEST_SUITE_END()
