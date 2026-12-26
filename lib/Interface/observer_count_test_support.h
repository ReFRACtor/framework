#ifndef OBSERVER_COUNT_TEST_SUPPORT_H
#define OBSERVER_COUNT_TEST_SUPPORT_H
// Test helper (plan FT9 step 4b): an Observer<T> that counts the
// messages it gets, and a check that add_observer and remove_observer
// of an Observable reach it.
#include "observer.h"
#include <boost/test/unit_test.hpp>
#include <sstream>

namespace FullPhysics {
template<class T> class CountObserver : public Observer<T> {
public:
  CountObserver() : n_add(0), n_remove(0), n_update(0) {}
  void notify_update(const T&) override { ++n_update; }
  void notify_add(T&) override { ++n_add; }
  void notify_remove(T&) override { ++n_remove; }
  int n_add, n_remove, n_update;
};

/// Add and remove an observer through the add_observer and
/// remove_observer defined by the class T (the qualified call runs T's
/// version even if Obj overrides it).
template<class T, class Obj> void check_add_remove_observer(Obj& O)
{
  CountObserver<T> c;
  O.T::add_observer(c);
  BOOST_CHECK_EQUAL(c.n_add, 1);
  BOOST_CHECK_EQUAL(c.n_remove, 0);
  O.T::remove_observer(c);
  BOOST_CHECK_EQUAL(c.n_add, 1);
  BOOST_CHECK_EQUAL(c.n_remove, 1);
}

/// What T's own print writes (the qualified call runs T's version).
template<class T, class Obj> std::string base_print(const Obj& O)
{
  std::ostringstream os;
  O.T::print(os);
  return os.str();
}
}
#endif
