#include "observer.h"
#include "unit_test_support.h"
#include "fp_serialize_support.h"
#include "observer_serialize_support.h"
#include "generic_object_map.h"
#include "pressure_sigma.h"
#include "state_vector.h"
#include <filesystem>
#include <thread>
#include <type_traits>
#include <vector>

using namespace FullPhysics;
using namespace blitz;

class ObservableTest : public Observable<ObservableTest> {
public:
  ObservableTest() = default;
  int v() const { return v_; }
  void v(int newv)
  {
    v_ = newv;
    notify_update_do(*this);
  }
  void add_observer(Observer<ObservableTest>& Obs) override
  {
    add_observer_do(Obs, *this);
  }
  void remove_observer(Observer<ObservableTest>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }
private:
  int v_{0};
};

class CacheInvalidatedObserverTest : public CacheInvalidatedObserver {
public:
  CacheInvalidatedObserverTest() = default;
  bool& cachev() { return cache_valid; }
};

class ObserverTest : public Observer<ObservableTest> {
public:
  ObserverTest() = default;
  int myv() { return myv_; }
  void notify_update(const ObservableTest& T) override { myv_ = T.v(); }
private:
  int myv_{-1};
};

// Removes itself from the observable it is told about.
class SelfRemovingObserverTest : public Observer<ObservableTest> {
public:
  SelfRemovingObserverTest() = default;
  void notify_update(const ObservableTest& T) override
  {
    ++n;
    const_cast<ObservableTest&>(T).remove_observer(*this);
  }
  int n{0};
};

class SelfRemovingCacheObserverTest : public CacheInvalidatedObserver {
public:
  explicit SelfRemovingCacheObserverTest(ObservableTest& T) : t(T) {}
  void invalidate_cache() override
  {
    ++n;
    t.remove_cache_invalidated_observer(*this);
  }
  ObservableTest& t;
  int n{0};
};

// Refuses to be added (notify_add throws), as a SubStateVectorObserver
// already attached to another state vector does.
class RefusingObserverTest : public Observer<ObservableTest> {
public:
  explicit RefusingObserverTest(bool With_object) : with_object(With_object) {}
  void notify_add([[maybe_unused]] ObservableTest& T) override
  {
    if(with_object)
      throw Exception("refused");
  }
  void notify_add() override
  {
    if(!with_object)
      throw Exception("refused");
  }
  void notify_update([[maybe_unused]] const ObservableTest& T) override { ++n; }
  bool with_object;
  int n{0};
};

// An Observable whose add_observer uses add_observer_do without the
// object (the other overload).
class ObservableNoObjectTest : public Observable<ObservableNoObjectTest> {
public:
  void v([[maybe_unused]] int newv) { notify_update_do(*this); }
  void add_observer(Observer<ObservableNoObjectTest>& Obs) override
  {
    add_observer_do(Obs);
  }
  void remove_observer(Observer<ObservableNoObjectTest>& Obs) override
  {
    remove_observer_do(Obs);
  }
};

class RefusingNoObjectObserverTest : public Observer<ObservableNoObjectTest> {
public:
  RefusingNoObjectObserverTest() = default;
  void notify_add() override { throw Exception("refused"); }
  void notify_update([[maybe_unused]] const ObservableNoObjectTest& T) override
  {
    ++n;
  }
  int n{0};
};

// Origin: F0 step 9, bug 188: copying an observer copied its this_obj, so
// registering the copy registered the original; copying an Observable
// copied its observer list. Copying (and moving) is a compile error.
static_assert(!std::is_copy_constructible<ObserverTest>::value &&
                  !std::is_move_constructible<ObserverTest>::value &&
                  !std::is_copy_assignable<ObserverTest>::value,
              "Observer can't be copied");
static_assert(
    !std::is_copy_constructible<CacheInvalidatedObserverTest>::value &&
        !std::is_move_constructible<CacheInvalidatedObserverTest>::value &&
        !std::is_copy_assignable<CacheInvalidatedObserverTest>::value,
    "CacheInvalidatedObserver can't be copied");
static_assert(!std::is_copy_constructible<ObservableTest>::value &&
                  !std::is_move_constructible<ObservableTest>::value &&
                  !std::is_copy_assignable<ObservableTest>::value,
              "Observable can't be copied");

// Writes its member as an archive of its own in the middle of the
// enclosing write, as pickling a Python object that holds a C++ object
// does.
namespace FullPhysics {
class NestedWriterTest : public GenericObject {
public:
  NestedWriterTest() = default;
  explicit NestedWriterTest(const boost::shared_ptr<GenericObject>& I)
    : inner(I)
  {
  }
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

// An Observable and an Observer that registers itself in its constructor
// and again in its load(), with serialization, as framework's classes
// that register in load() do.
namespace FullPhysics {
class ObservableLoadTest : public Observable<ObservableLoadTest> {
public:
  explicit ObservableLoadTest(int V = 0) : v_(V) {}
  int v() const { return v_; }
  void v(int newv)
  {
    v_ = newv;
    notify_update_do(*this);
  }
  void add_observer(Observer<ObservableLoadTest>& Obs) override
  {
    add_observer_do(Obs, *this);
  }
  void remove_observer(Observer<ObservableLoadTest>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }
private:
  int v_;
  friend class boost::serialization::access;
  template<class Archive> void serialize(Archive& ar, const unsigned int)
  {
    ar& FP_NVP2("Observable", FP_BASE_OBJECT(Observable<ObservableLoadTest>)) &
        FP_NVP_(v);
  }
};
}
FP_EXPORT_KEY(ObservableLoadTest);
FP_EXPORT_OBSERVER_KEY(ObservableLoadTest);

namespace FullPhysics {
class ObserverLoadTest : public Observer<ObservableLoadTest> {
public:
  ObserverLoadTest() = default;
  explicit ObserverLoadTest(const boost::shared_ptr<ObservableLoadTest>& O)
    : observed(O)
  {
    observed->add_observer(*this);
  }
  void notify_update(const ObservableLoadTest&) override { ++count; }
  int count = 0;
  boost::shared_ptr<ObservableLoadTest> observed;
private:
  friend class boost::serialization::access;
  template<class Archive> void save(Archive& ar, const unsigned int) const
  {
    ar << FP_NVP2("Observer", FP_BASE_OBJECT(Observer<ObservableLoadTest>))
       << FP_NVP(observed);
  }
  template<class Archive> void load(Archive& ar, const unsigned int)
  {
    ar >> FP_NVP2("Observer", FP_BASE_OBJECT(Observer<ObservableLoadTest>)) >>
        FP_NVP(observed);
    observed->add_observer(*this);
  }
  FP_SPLIT_MEMBER();
};
}
FP_EXPORT_KEY(ObserverLoadTest);
FP_OBSERVER_SERIALIZE(ObservableLoadTest);
BOOST_CLASS_EXPORT_IMPLEMENT(FullPhysics::ObservableLoadTest);
BOOST_CLASS_EXPORT_IMPLEMENT(FullPhysics::ObserverLoadTest);

namespace {
// "b" a state vector and "c" a pressure registered with it, written
// after "a" (the map is sorted by key), which with With_nested writes an
// archive of its own.
boost::shared_ptr<GenericObjectMap> nested_map(bool With_nested)
{
  auto m = boost::make_shared<GenericObjectMap>();
  Array<double, 1> a(3), b(3);
  a = 0;
  b = 0.3, 0.6, 1.0;
  if(With_nested)
    m->set_generic("a", boost::make_shared<NestedWriterTest>(
                            boost::make_shared<PressureSigma>(a, b, 7)));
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

namespace {
// An ObservableLoadTest with value 2 and three observers that are not in
// the map: an ObserverLoadTest, a cache observer, and a cache observer
// that has been destroyed. The observers are returned so they stay alive.
struct OutsideObservers {
  boost::shared_ptr<GenericObjectMap> m;
  boost::shared_ptr<ObservableLoadTest> o;
  boost::shared_ptr<ObserverLoadTest> obs;
  boost::shared_ptr<CacheInvalidatedObserverTest> cobs;
};

OutsideObservers outside_observers()
{
  OutsideObservers r;
  r.o = boost::make_shared<ObservableLoadTest>(2);
  r.obs = boost::make_shared<ObserverLoadTest>(r.o);
  r.cobs = boost::make_shared<CacheInvalidatedObserverTest>();
  r.o->add_cache_invalidated_observer(*r.cobs);
  {
    auto dead = boost::make_shared<CacheInvalidatedObserverTest>();
    r.o->add_cache_invalidated_observer(*dead);
  }
  r.m = boost::make_shared<GenericObjectMap>();
  r.m->set_generic("a", r.o);
  return r;
}

// The same map with an ObservableLoadTest that has no observers
boost::shared_ptr<GenericObjectMap> no_observers()
{
  auto m = boost::make_shared<GenericObjectMap>();
  m->set_generic("a", boost::make_shared<ObservableLoadTest>(2));
  return m;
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

BOOST_AUTO_TEST_CASE(proper_cleanup)
{
  ObservableTest t;
  boost::shared_ptr<ObserverTest> t2(new ObserverTest);
  boost::shared_ptr<CacheInvalidatedObserverTest> t3(
      new CacheInvalidatedObserverTest);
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
  boost::shared_ptr<Observer<ObservableTest>> o(new ObserverTest);
  t.add_observer_and_keep_reference(o);
  t.v(7);
  BOOST_CHECK_EQUAL(boost::dynamic_pointer_cast<ObserverTest>(o)->myv(), 7);
  boost::shared_ptr<CacheInvalidatedObserverTest> c(
      new CacheInvalidatedObserverTest);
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
  BOOST_CHECK_CLOSE(boost::dynamic_pointer_cast<PressureSigma>(
                        mr->get<NestedWriterTest>("a")->inner)
                        ->surface_pressure()
                        .value.value(),
                    7, 1e-10);
  BOOST_CHECK(observer_kept(*mr));
  mr =
      serialize_read_binary_string<GenericObjectMap>(serialize_write_binary(m));
  BOOST_REQUIRE(mr);
  BOOST_CHECK(observer_kept(*mr));
  // The suite may run before any other test made test_out
  std::filesystem::create_directories("test_out");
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
  std::vector<boost::shared_ptr<GenericObjectMap>> maps{nested_map(true),
                                                        nested_map(false)};
  std::vector<int> bad(2, 0);
  {
    std::vector<std::thread> threads;
    threads.reserve(2);
    for(std::size_t i = 0; i < 2; ++i)
      threads.emplace_back([&, i] {
        for(int rep = 0; rep < 20; ++rep) {
          auto mr = serialize_read_binary_string<GenericObjectMap>(
              serialize_write_binary(maps[i]));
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

// Origin: F0 step 9, bug 186: an observer that registers itself in its
// load(), read from inside its Observable's observer list (the Observable
// is read first), registered before its entry of the list was read, so it
// was in the list twice and notified twice
BOOST_AUTO_TEST_CASE(observer_registered_in_load_once)
{
  auto o = boost::make_shared<ObservableLoadTest>(2);
  auto obs = boost::make_shared<ObserverLoadTest>(o);
  auto m = boost::make_shared<GenericObjectMap>();
  m->set_generic("a", o);
  m->set_generic("b", obs);
  std::string d = serialize_write_string(m);
  auto mr = serialize_read_string<GenericObjectMap>(d);
  BOOST_REQUIRE(mr);
  auto o2 = mr->get<ObservableLoadTest>("a");
  auto obs2 = mr->get<ObserverLoadTest>("b");
  BOOST_REQUIRE(o2 && obs2);
  BOOST_CHECK(obs2->observed == o2);
  // Writing it again gives the same archive
  BOOST_CHECK(serialize_write_string(mr) == d);
  o2->v(3);
  BOOST_CHECK_EQUAL(obs2->count, 1);
}

// Origin: F0 step 9a, bug 189 (ruling (e), 2026-12-11): an observer that
// isn't in the archive was written as a null entry of the observer list
// (and an expired one too). The entries were read back as null and kept,
// so a class whose load() registers new observers (ChapmanBoaRT's caches)
// wrote more null entries with each round trip. Now such entries aren't
// written at all.
BOOST_AUTO_TEST_CASE(observers_outside_archive_not_written)
{
  auto r = outside_observers();
  auto m0 = no_observers();
  BOOST_CHECK(serialize_write_string(r.m) == serialize_write_string(m0));
  BOOST_CHECK(serialize_write_binary(r.m) == serialize_write_binary(m0));
  // An observer that is in the archive is still written, and the
  // archive read back writes the same bytes
  r.m->set_generic("b", r.obs);
  std::string d = serialize_write_string(r.m);
  auto mr = serialize_read_string<GenericObjectMap>(d);
  BOOST_REQUIRE(mr);
  BOOST_CHECK(serialize_write_string(mr) == d);
  auto o2 = mr->get<ObservableLoadTest>("a");
  auto obs2 = mr->get<ObserverLoadTest>("b");
  BOOST_REQUIRE(o2 && obs2);
  o2->v(3);
  BOOST_CHECK_EQUAL(obs2->count, 1);
}

// Origin: F0 step 9a, bug 189 (ruling (e), 2026-12-11): an archive
// written before (in/observer/observable_null_entries.xml, the map of
// outside_observers() written by the code of 2026-12-11) has null entries
// in the observer lists. It still reads, the null entries are dropped,
// so writing it again gives the archive of an observable with no
// observers.
BOOST_AUTO_TEST_CASE(null_entries_dropped_on_load)
{
  std::string fname =
      test_data_dir() + "in/observer/observable_null_entries.xml";
  auto m0 = no_observers();
  auto mr = serialize_read<GenericObjectMap>(fname);
  BOOST_REQUIRE(mr);
  BOOST_CHECK(serialize_write_string(mr) == serialize_write_string(m0));
  BOOST_CHECK(serialize_write_binary(mr) == serialize_write_binary(m0));
  auto o2 = mr->get<ObservableLoadTest>("a");
  BOOST_REQUIRE(o2);
  BOOST_CHECK_EQUAL(o2->v(), 2);
  o2->v(3);
  BOOST_CHECK_EQUAL(o2->v(), 3);
}

// Origin: review pass 1, S30. The observer was kept although it wasn't added.
BOOST_AUTO_TEST_CASE(refused_observer_not_kept)
{
  Array<double, 1> a(2), b(2);
  a = 0, 0;
  b = 0.1, 1;
  boost::shared_ptr<PressureSigma> p(new PressureSigma(a, b, 1e5));
  StateVector sv1, sv2;
  sv1.add_observer(*p);
  boost::shared_ptr<Observer<StateVector>> obs(p);
  const long before = p.use_count();
  CHECK_THROW_EXCEPTION_CONTAINS(sv2.add_observer_and_keep_reference(obs),
                                 "can only be attached to one state vector");
  BOOST_CHECK_EQUAL(p.use_count(), before);
}

BOOST_AUTO_TEST_SUITE_END()
