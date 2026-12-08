#include "hdf_file_generating.h"
#include "unit_test_support.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(hdf_file_generating, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(print)
{
  add_file_to_cleanup("hdf_file_generating.h5");
  HdfFileGenerating h("hdf_file_generating.h5");
  std::string s = h.print_to_string();
  BOOST_CHECK(s.find("HdfFileGenerating") != std::string::npos);
  BOOST_CHECK(s.find("hdf_file_generating.h5") != std::string::npos);
  h.hdf_file().write_field("/Value", 1.5);
  h.close();
}

BOOST_AUTO_TEST_SUITE_END()
