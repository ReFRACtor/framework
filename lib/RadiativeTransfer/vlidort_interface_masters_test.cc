#include "vlidort_interface_masters.h"
#include "temporary_file.h"
#include "unit_test_support.h"
#include "serialize_function.h"
#include <tuple>
#include <cstdint>
#include <cstring>
#include <fstream>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(vlidort_interface_masters, GlobalFixture)

// Origin: F1 before starting (the multiview check), bug 219. An archive
// whose Fortran record image was written with other VLIDORT maxima (the
// multiview build reading the committed golden archives) ended the
// process. A shorter image stands in for one from a build with smaller
// maxima: the load now throws, naming the cause. The LIDORT twin is in
// lidort_interface_masters_test.cc.
BOOST_AUTO_TEST_CASE(record_image_of_other_dimensions_throws)
{
  auto m = boost::make_shared<VLidort_Lps_Masters>();
  const TemporaryFile f;
  m->write_fortran_file(f.file_name());
  const std::string image = f.content();
  const std::uint64_t sz = image.size();
  std::string a = serialize_write_binary(m);
  // The image is stored as its length (8 bytes) followed by its bytes
  std::string len(reinterpret_cast<const char*>(&sz), sizeof(sz));
  std::size_t pos = a.find(len + image.substr(0, 64));
  BOOST_REQUIRE(pos != std::string::npos);
  BOOST_REQUIRE(pos + 8 + sz <= a.size());
  std::uint64_t shorter = sz - 8;
  std::memcpy(&a[pos], &shorter, sizeof(shorter));
  a.erase(pos + 8 + shorter, 8);
  BOOST_CHECK_EXCEPTION(
      std::ignore = serialize_read_binary(a), Exception,
      [&](const Exception& e) {
        std::string w = e.what();
        return w.contains("VLidort_Lps_Masters") &&
               w.contains("written by a build with other VLIDORT dimensions");
      });
  // The unchanged archive still reads
  BOOST_CHECK(serialize_read_binary(serialize_write_binary(m)));
}

BOOST_AUTO_TEST_SUITE_END()
