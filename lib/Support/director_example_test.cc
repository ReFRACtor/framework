#include "director_example.h"
#include "unit_test_support.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(director_example, GlobalFixture)

// Origin: plan FT9 step 4a (the python side is python/test/director_example_test.py)
BOOST_AUTO_TEST_CASE(accessors)
{
  boost::shared_ptr<DirectorExample> a =
      boost::make_shared<DirectorExample>(3, "a");
  BOOST_CHECK_EQUAL(a->value_to_add(), 3);
  a->value_to_add(5);
  BOOST_CHECK_EQUAL(a->value_to_add(), 5);
  BOOST_CHECK_EQUAL(a->func(1), 6);
  BOOST_CHECK_EQUAL(a->name(), "a");
  DirectorExampleWeakPtr w(a);
  BOOST_CHECK(w.a() == a);
  BOOST_CHECK_EQUAL(w.use_count(), 1);
  BOOST_CHECK(!w.expired());
  BOOST_CHECK(w.print_to_string().find("DirectorExampleWeakPtr") !=
              std::string::npos);
  a.reset();
  BOOST_CHECK(w.expired());
  BOOST_CHECK(w.print_to_string().find("None") != std::string::npos);
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(user)
{
  boost::shared_ptr<DirectorExample> a =
      boost::make_shared<DirectorExample>(1, "a");
  boost::shared_ptr<DirectorExample> b =
      boost::make_shared<DirectorExample>(10, "b");
  DirectorExampleUser u;
  BOOST_CHECK_EQUAL(u.print_to_string(), "DirectorExampleUser");
  std::vector<boost::shared_ptr<DirectorExample>> v;
  v.push_back(a);
  v.push_back(b);
  u.set_vec(v);
  BOOST_CHECK_EQUAL(u.value_vec().size(), 2u);
  std::vector<std::vector<boost::shared_ptr<DirectorExample>>> vv;
  vv.push_back(v);
  u.set_vec_vec(vv);
  BOOST_CHECK_EQUAL(u.value_vec_vec().size(), 1u);
  BOOST_CHECK_EQUAL(u.apply_func(5, 1), 15);
  BOOST_CHECK_EQUAL(u.apply_func(5, 0, 0), 6);
  std::vector<int> vi(2, 4);
  u.set_vec_int(vi);
  BOOST_CHECK_EQUAL(u.value_vec_int().size(), 2u);
  std::vector<std::vector<int>> vvi(1, vi);
  u.set_vec_vec_int(vvi);
  BOOST_CHECK_EQUAL(u.value_vec_vec_int().size(), 1u);
  u.set_value(b);
  BOOST_CHECK(u.value() == b);
  BOOST_CHECK_EQUAL(u.apply_func(5), 15);
}

BOOST_AUTO_TEST_SUITE_END()
