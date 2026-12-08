#include "aerosol_extinction_level.h"
#include "met_data_fixture.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(aerosol_extinction_level, MetDataFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(names)
{
  Array<double, 1> coeffs(19);
  coeffs = 1e-3;
  AerosolExtinctionLevel a(pressure, coeffs, "Kahn_2b");
  BOOST_CHECK(check_snapshot("sub_state_identifier", a.sub_state_identifier()));
  BOOST_CHECK(check_snapshot("model_short_name", a.model_short_name()));
  BOOST_CHECK(check_snapshot("state_vector_name_0", a.state_vector_name_i(0)));
  BOOST_CHECK_EQUAL(a.aerosol_name(), "Kahn_2b");
  BOOST_CHECK(a.print_to_string().find("AerosolExtinctionLevel") !=
              std::string::npos);
}

BOOST_AUTO_TEST_SUITE_END()
