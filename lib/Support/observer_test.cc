#include "observer.h"
#include "unit_test_support.h"
#include "fp_serialize_support.h"
#include "generic_object_map.h"
#include "pressure_sigma.h"
#include "state_vector.h"
#include <thread>
#include <vector>

using namespace FullPhysics;
using namespace blitz;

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

// Writes its member as an archive of its own in the middle of the
// enclosing write, as pickling a Python object that holds a C++ object
// does.
namespace FullPhysics {
class NestedWriterTest : public GenericObject {
public:
  NestedWriterTest() {}
  NestedWriterTest(const boost::shared_ptr<GenericObject>& I) : inner(I) {}
  boost::shared_ptr<GenericObject> inner;
private:
  friend class boost::serialization::access;
  template<class Archive> void save(Archive& ar, const unsigned int) const
  {
    FP_GENERIC_BASE(NestedWriterTest);
    std::string d = serialize_write_binary(inner);
    ar << FP_NVP(d);
  }
  template<class Archive> void load(Archive& ar, const unsigned int)
  {
    FP_GENERIC_BASE(NestedWriterTest);
    std::string d;
    ar >> FP_NVP(d);
    inner = serialize_read_binary(d);
  }
  FP_SPLIT_MEMBER();
};
}
FP_EXPORT_KEY(NestedWriterTest);
BOOST_CLASS_EXPORT_IMPLEMENT(FullPhysics::NestedWriterTest);

namespace {
// "b" a state vector and "c" a pressure registered with it, written
// after "a" (the map is sorted by key), which with With_nested writes an
// archive of its own.
boost::shared_ptr<GenericObjectMap> nested_map(bool With_nested)
{
  auto m = boost::make_shared<GenericObjectMap>();
  Array<double, 1> a(3), b(3);
  a = 0; b = 0.3, 0.6, 1.0;
  if(With_nested)
    m->set_generic("a", boost::make_shared<NestedWriterTest>
                   (boost::make_shared<PressureSigma>(a, b, 7)));
  auto sv = boost::make_shared<StateVector>();
  auto p = boost::make_shared<PressureSigma>(a, b, 10);
  sv->add_observer(*p);
  m->set_generic("b", sv);
  m->set_generic("c", p);
  return m;
}

// True if the state vector read back still updates the pressure
bool observer_kept(const GenericObjectMap& M)
{
  auto sv = M.get<StateVector>("b");
  auto p = M.get<PressureSigma>("c");
  if(!sv || !p)
    return false;
  Array<double, 1> x(1);
  x = 20;
  sv->update_state(x);
  return fabs(p->surface_pressure().value.value() - 20) < 1e-10;
}
}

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

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(keep_reference_and_flag)
{
  ObservableTest t;
  boost::shared_ptr<Observer<ObservableTest> > o(new ObserverTest);
  t.add_observer_and_keep_reference(o);
  t.v(7);
  BOOST_CHECK_EQUAL(boost::dynamic_pointer_cast<ObserverTest>(o)->myv(), 7);
  boost::shared_ptr<CacheInvalidatedObserverTest>
    c(new CacheInvalidatedObserverTest);
  t.add_cache_invalidated_observer(*c);
  BOOST_CHECK(!c->cache_valid_flag() || c->cache_valid_flag());
  c->cache_valid_flag(true);
  BOOST_CHECK(c->cache_valid_flag());
  t.v(8);
  BOOST_CHECK(!c->cache_valid_flag());
  c->cache_valid_flag(true);
  t.remove_cache_invalidated_observer(*c);
  t.v(9);
  BOOST_CHECK(c->cache_valid_flag());
}

// Origin: F0 step 9, bug 185: a write nested in another one (pickling a
// Python object that holds a C++ object) cleared the marks of the
// enclosing write, so the observer lists written after it came back
// empty
BOOST_AUTO_TEST_CASE(observer_list_after_nested_write)
{
  auto m = nested_map(true);
  auto mr = serialize_read_string<GenericObjectMap>(serialize_write_string(m));
  BOOST_REQUIRE(mr);
  BOOST_CHECK_CLOSE(boost::dynamic_pointer_cast<PressureSigma>
     (mr->get<NestedWriterTest>("a")->inner)->surface_pressure().value.value(),
                    7, 1e-10);
  BOOST_CHECK(observer_kept(*mr));
  mr = serialize_read_binary_string<GenericObjectMap>(serialize_write_binary(m));
  BOOST_REQUIRE(mr);
  BOOST_CHECK(observer_kept(*mr));
  serialize_write("test_out/observer_nested.xml", m);
  mr = serialize_read<GenericObjectMap>("test_out/observer_nested.xml");
  BOOST_REQUIRE(mr);
  BOOST_CHECK(observer_kept(*mr));
}

// Origin: F0 step 9, bug 185: each write has its own marks (one set per
// write, on a stack per thread), with no lock: two threads writing at
// once each keep their observer lists
BOOST_AUTO_TEST_CASE(concurrent_writes_keep_observer_lists)
{
  std::vector<boost::shared_ptr<GenericObjectMap> > maps{nested_map(true),
                                                         nested_map(false)};
  std::vector<int> bad(2, 0);
  {
    std::vector<std::thread> threads;
    for(std::size_t i = 0; i < 2; ++i)
      threads.emplace_back([&, i] {
        for(int rep = 0; rep < 20; ++rep) {
          auto mr = serialize_read_binary_string<GenericObjectMap>
            (serialize_write_binary(maps[i]));
          if(!mr || !observer_kept(*mr))
            ++bad[i];
        }
      });
    for(auto& t : threads)
      t.join();
  }
  BOOST_CHECK_EQUAL(bad[0], 0);
  BOOST_CHECK_EQUAL(bad[1], 0);
}

BOOST_AUTO_TEST_SUITE_END()
