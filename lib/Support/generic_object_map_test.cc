#include "generic_object_map.h"
#include "generic_object.h"
#include "unit_test_support.h"
// Origin: F0 step 9, bug 183: serialize_shared_ptr.h a second time
// (fp_serialize_support.h includes it too) checks its include guard
#include "fp_serialize_support.h"
#include "serialize_shared_ptr.h"
#include "serialize_function.h"
#include <filesystem>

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

// Origin: F0 step 9, bug 93: /dev/full accepts open and fails every write
// with "No space left on device". Every write must throw, naming the
// file: a small archive (written only when the file is closed) and a
// large one (written during the archive), plain and .gz. Small archives
// "succeeded", and a gzip write error hung at 100% CPU.
BOOST_AUTO_TEST_CASE(write_full_disk)
{
  if(!std::filesystem::exists("/dev/full")) {
    BOOST_TEST_MESSAGE("no /dev/full, skipped");
    return;
  }
  boost::shared_ptr<GenericObjectMap> small(new GenericObjectMap);
  small->set_generic("a", boost::make_shared<GenericObject>());
  boost::shared_ptr<GenericObjectMap> large(new GenericObjectMap);
  for(int i = 0; i < 20000; ++i)
    large->set_generic("a" + std::to_string(i),
                       boost::make_shared<GenericObject>());
  std::filesystem::create_directories("test_out");
  for(std::string f : {"test_out/full.xml", "test_out/full.xml.gz",
                       "test_out/full.bin", "test_out/full.bin.gz"}) {
    std::filesystem::remove(f);
    std::filesystem::create_symlink("/dev/full", f);
    const bool xml = (f.find(".xml") != std::string::npos);
    for(int i = 0; i < 2; ++i) {
      boost::shared_ptr<GenericObject> obj = (i == 0 ? small : large);
      BOOST_TEST_CONTEXT(f << (i == 0 ? " small" : " large"))
      {
        BOOST_CHECK_EXCEPTION(
            xml ? serialize_write(f, obj) : serialize_write_binary(f, obj),
            std::runtime_error, [&](const std::runtime_error& e) {
              const std::string w = e.what();
              return w.find("Trouble writing file " + f +
                            ": No space left on device") != std::string::npos;
            });
      }
    }
  }
}

// Origin: F0 step 9, bug 93: a file in a directory that doesn't exist
// can't be opened. This "succeeded", writing nothing.
BOOST_AUTO_TEST_CASE(write_unopenable_file)
{
  boost::shared_ptr<GenericObject> obj(new GenericObject);
  const std::string f = "test_out/no_such_dir/t.xml";
  BOOST_CHECK_EXCEPTION(serialize_write(f, obj), std::runtime_error,
                        [&](const std::runtime_error& e) {
                          const std::string w = e.what();
                          return w.find("Trouble opening file " + f +
                                        " for writing: No such file or "
                                        "directory") != std::string::npos;
                        });
  BOOST_CHECK(!std::filesystem::exists("test_out/no_such_dir"));
}

BOOST_AUTO_TEST_SUITE_END()
