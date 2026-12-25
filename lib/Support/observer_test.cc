#include "observer.h"
#include "unit_test_support.h"
#include <vector>
#include "state_vector.h"
#include "pressure_sigma.h"

using namespace FullPhysics;

class ObservableTest : public Observable<ObservableTest> {
public:
  ObservableTest() :v_(0) {}
  virtual ~ObservableTest() {}
  int v() const { return v_;}
  void v(int newv) { v_ = newv; notify_update_do(*this);}
  virtual void add_observer(Observer<ObservableTest>& Obs) 
  { add_observer_do(Obs, *this);}
  virtual void remove_observer(Observer<ObservableTest>& Obs) 
  { remove_observer_do(Obs, *this);}
private:
  int v_;
};

class CacheInvalidatedObserverTest : public CacheInvalidatedObserver {
public:
  CacheInvalidatedObserverTest() {}
  virtual ~CacheInvalidatedObserverTest() {}
  bool& cachev() { return cache_valid; }
};
  
class ObserverTest : public Observer<ObservableTest> {
public:
  ObserverTest() : myv_(-1) {}
  virtual ~ObserverTest() {}
  int myv() { return myv_; }
  virtual void notify_update(const ObservableTest& T)
  {
    myv_ = T.v();
  }
private:
  int myv_;
};

// Removes itself from the observable it is told about.
class SelfRemovingObserverTest : public Observer<ObservableTest> {
public:
  SelfRemovingObserverTest() : n(0) {}
  virtual void notify_update(const ObservableTest& T)
  {
    ++n;
    const_cast<ObservableTest&>(T).remove_observer(*this);
  }
  int n;
};

class SelfRemovingCacheObserverTest : public CacheInvalidatedObserver {
public:
  SelfRemovingCacheObserverTest(ObservableTest& T) : t(T), n(0) {}
  virtual void invalidate_cache()
  {
    ++n;
    t.remove_cache_invalidated_observer(*this);
  }
  ObservableTest& t;
  int n;
};

// Refuses to be added (notify_add throws), as a SubStateVectorObserver
// already attached to another state vector does.
class RefusingObserverTest : public Observer<ObservableTest> {
public:
  RefusingObserverTest(bool With_object) : with_object(With_object), n(0) {}
  virtual void notify_add(ObservableTest& UNUSED(T))
  { if(with_object) throw Exception("refused"); }
  virtual void notify_add()
  { if(!with_object) throw Exception("refused"); }
  virtual void notify_update(const ObservableTest& UNUSED(T)) { ++n; }
  bool with_object;
  int n;
};

// An Observable whose add_observer uses add_observer_do without the
// object (the other overload).
class ObservableNoObjectTest : public Observable<ObservableNoObjectTest> {
public:
  void v(int UNUSED(newv)) { notify_update_do(*this);}
  virtual void add_observer(Observer<ObservableNoObjectTest>& Obs)
  { add_observer_do(Obs);}
  virtual void remove_observer(Observer<ObservableNoObjectTest>& Obs)
  { remove_observer_do(Obs);}
};

class RefusingNoObjectObserverTest : public Observer<ObservableNoObjectTest> {
public:
  RefusingNoObjectObserverTest() : n(0) {}
  virtual void notify_add() { throw Exception("refused"); }
  virtual void notify_update(const ObservableNoObjectTest& UNUSED(T)) { ++n; }
  int n;
};

BOOST_FIXTURE_TEST_SUITE(observer, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  ObservableTest t;
  ObserverTest t2;
  CacheInvalidatedObserverTest t3;
  t3.cachev() = true;
  t.add_observer(t2);
  t.add_cache_invalidated_observer(t3);
  BOOST_CHECK_EQUAL(t2.myv(), -1);
  BOOST_CHECK_EQUAL(t3.cachev(), true);
  t.v(10);
  BOOST_CHECK_EQUAL(t2.myv(), 10);
  BOOST_CHECK_EQUAL(t3.cachev(), false);
}

BOOST_AUTO_TEST_CASE(proper_cleanup)
{
  ObservableTest t;
  boost::shared_ptr<ObserverTest> t2(new ObserverTest);
  boost::shared_ptr<CacheInvalidatedObserverTest>
    t3(new CacheInvalidatedObserverTest);
  t3->cachev() = true;
  t.add_observer(*t2);
  t.add_cache_invalidated_observer(*t3);
  BOOST_CHECK_EQUAL(t2->myv(), -1);
  BOOST_CHECK_EQUAL(t3->cachev(), true);
  t.v(10);
  BOOST_CHECK_EQUAL(t2->myv(), 10);
  BOOST_CHECK_EQUAL(t3->cachev(), false);
  t2.reset();
  t3.reset();
  t.v(10);
}

// Origin: F0 step 9, bug 111: an observer removing itself in
// notify_update (or a cache observer in invalidate_cache) erased the list
// element the notification loop was on.
BOOST_AUTO_TEST_CASE(observer_removes_itself_during_notification)
{
  ObservableTest t;
  SelfRemovingObserverTest o1, o2;
  SelfRemovingCacheObserverTest c1(t), c2(t);
  t.add_observer(o1);
  t.add_observer(o2);
  t.add_cache_invalidated_observer(c1);
  t.add_cache_invalidated_observer(c2);
  t.v(1);
  t.v(2);
  BOOST_CHECK_EQUAL(o1.n, 1);
  BOOST_CHECK_EQUAL(o2.n, 1);
  BOOST_CHECK_EQUAL(c1.n, 1);
  BOOST_CHECK_EQUAL(c2.n, 1);
}

// Origin: F0 step 9, bug 123: an observer whose notify_add threw stayed
// in the list and got the updates. Each notify_add and each overload of
// add_observer_do.
BOOST_AUTO_TEST_CASE(failed_add_leaves_no_observer)
{
  ObservableTest t;
  RefusingObserverTest o1(true), o2(false);
  BOOST_CHECK_THROW(t.add_observer(o1), Exception);
  BOOST_CHECK_THROW(t.add_observer(o2), Exception);
  t.v(1);
  BOOST_CHECK_EQUAL(o1.n, 0);
  BOOST_CHECK_EQUAL(o2.n, 0);
  ObservableNoObjectTest t2;
  RefusingNoObjectObserverTest o3;
  BOOST_CHECK_THROW(t2.add_observer(o3), Exception);
  t2.v(1);
  BOOST_CHECK_EQUAL(o3.n, 0);
}

BOOST_AUTO_TEST_SUITE_END()
