#include "generic_object_map.h"
#include "generic_object.h"
#include "unit_test_support.h"
// Origin: F0 step 9, bug 183: serialize_shared_ptr.h a second time
// (fp_serialize_support.h includes it too) checks its include guard
#include "fp_serialize_support.h"
#include "serialize_shared_ptr.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(generic_object_map, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(set_and_get)
{
  GenericObjectMap m;
  boost::shared_ptr<GenericObject> g(new GenericObject);
  m.set_generic("a", g);
  BOOST_CHECK(m.get_generic("a") == g);
  BOOST_CHECK(!m.get_generic("missing"));
  BOOST_CHECK_EQUAL(m.keys().size(), 1u);
  BOOST_CHECK_EQUAL(m.keys()[0], "a");
  BOOST_CHECK_EQUAL(m.print_to_string(), "GenericObjectMap");
}

// Origin: plan F0 step 10 (keys() moved from boost::range to std::ranges)
BOOST_AUTO_TEST_CASE(keys_in_order)
{
  GenericObjectMap m;
  BOOST_CHECK(m.keys().empty());
  boost::shared_ptr<GenericObject> g(new GenericObject);
  m.set_generic("c", g);
  m.set_generic("a", g);
  m.set_generic("b", g);
  std::vector<std::string> expect = {"a", "b", "c"};
  BOOST_CHECK(m.keys() == expect);
}

BOOST_AUTO_TEST_SUITE_END()
