#include "pressure_imp_base.h"
#include "temperature_imp_base.h"
#include "unit_test_support.h"
using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(pressure_imp_base, GlobalFixture)

// Origin: F0 step 9, bug 63: the caches of PressureImpBase and
// TemperatureImpBase, written through a GenericObject pointer (the path
// pickling takes), threw "unregistered void cast ...<-GenericObject":
// their serialize() names CalculationCache as the base, which registers
// no cast to GenericObject
BOOST_AUTO_TEST_CASE(caches_written_as_generic_object)
{
  boost::shared_ptr<GenericObject> pc = boost::make_shared<PressureImpBaseCache>();
  boost::shared_ptr<GenericObject> tc = boost::make_shared<TemperatureImpBaseCache>();
  BOOST_CHECK(serialize_read_string<PressureImpBaseCache>
              (serialize_write_string(pc)));
  BOOST_CHECK(serialize_read_string<TemperatureImpBaseCache>
              (serialize_write_string(tc)));
  BOOST_CHECK(serialize_read_binary_string<PressureImpBaseCache>
              (serialize_write_binary(pc)));
  BOOST_CHECK(serialize_read_binary_string<TemperatureImpBaseCache>
              (serialize_write_binary(tc)));
}

BOOST_AUTO_TEST_SUITE_END()
