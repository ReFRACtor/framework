#include "vlidort_interface_masters.h"
#include "unit_test_support.h"
#include "serialize_function.h"
#include <boost/filesystem.hpp>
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
  boost::filesystem::path f = boost::filesystem::unique_path();
  m->write_fortran_file(f.string());
  std::uint64_t sz = boost::filesystem::file_size(f);
  std::string image(sz, '\0');
  std::ifstream(f.string(), std::ios::binary)
      .read(&image[0], static_cast<std::streamsize>(sz));
  boost::filesystem::remove(f);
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
      serialize_read_binary(a), Exception, [&](const Exception& e) {
        std::string w = e.what();
        return w.find("VLidort_Lps_Masters") != std::string::npos &&
               w.find("written by a build with other VLIDORT dimensions") !=
                   std::string::npos;
      });
  // The unchanged archive still reads
  BOOST_CHECK_NO_THROW(serialize_read_binary(serialize_write_binary(m)));
}

BOOST_AUTO_TEST_SUITE_END()
