#include "temporary_file.h"
#include "fp_exception.h"
#include "unit_test_support.h"
#include <cstdlib>
#include <filesystem>
#include <fstream>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(temporary_file, GlobalFixture)

// Origin: modernization plan F2 (Boost.Filesystem's unique_path replaced)
BOOST_AUTO_TEST_CASE(created_and_removed)
{
  std::string name;
  {
    TemporaryFile a;
    TemporaryFile b;
    name = a.file_name();
    BOOST_CHECK_NE(name, b.file_name());
    BOOST_CHECK(std::filesystem::path(name).parent_path() ==
                std::filesystem::path(b.file_name()).parent_path());
    BOOST_CHECK(std::filesystem::exists(name));
    BOOST_CHECK_EQUAL(a.content(), "");
    const std::string data("a\0b\nc", 5);
    std::ofstream(name, std::ios::binary) << data;
    BOOST_CHECK_EQUAL(a.content(), data);
  }
  BOOST_CHECK(!std::filesystem::exists(name));
}

BOOST_AUTO_TEST_CASE(already_removed)
{
  TemporaryFile a;
  std::filesystem::remove(a.file_name());
  // The destructor doesn't throw
}

BOOST_AUTO_TEST_SUITE_END()
