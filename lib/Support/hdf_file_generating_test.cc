#include "hdf_file_generating.h"
#include "unit_test_support.h"
#include <sys/stat.h>
#include <unistd.h>
#include <cstdlib>
#include <filesystem>
#include <stdexcept>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(hdf_file_generating, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(print)
{
  add_file_to_cleanup("hdf_file_generating.h5");
  HdfFileGenerating h("hdf_file_generating.h5");
  std::string s = h.print_to_string();
  BOOST_CHECK(s.contains("HdfFileGenerating"));
  BOOST_CHECK(s.contains("hdf_file_generating.h5"));
  h.hdf_file().write_field("/Value", 1.5);
  h.close();
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(rename_failure)
{
  // The final name is a directory with something in it, so the file
  // can't take its name
  mkdir("hdf_file_generating_dir", 0755);
  mkdir("hdf_file_generating_dir/sub", 0755);
  add_file_to_cleanup("hdf_file_generating_dir.generating");
  {
    HdfFileGenerating h("hdf_file_generating_dir");
    h.hdf_file().write_field("/Value", 1.5);
    CHECK_THROW_EXCEPTION_CONTAINS(
        h.close(),
        "Trouble renaming the file hdf_file_generating_dir.generating to "
        "hdf_file_generating_dir");
    h.abandon();
  }
  // The destructor can't throw, the process would end
  // Origin: F1 step 5, bug 233
  {
    HdfFileGenerating h("hdf_file_generating_dir");
    h.hdf_file().write_field("/Value", 1.5);
  }
  rmdir("hdf_file_generating_dir/sub");
  rmdir("hdf_file_generating_dir");
}

// Origin: review pass 1, S15. The destructor gave a half written file the
// final name, and an older file was removed when the new one was started.
BOOST_AUTO_TEST_CASE(exception_keeps_old_file)
{
  const std::string f = "hdf_file_generating_old.h5";
  add_file_to_cleanup(f);
  {
    HdfFileGenerating h(f);
    h.hdf_file().write_field("/old", 1.5);
  }
  auto fail = [&]() {
    HdfFileGenerating h(f);
    h.hdf_file().write_field("/new", 2.5);
    BOOST_CHECK(std::filesystem::exists(f));
    throw std::runtime_error("in the middle");
  };
  BOOST_CHECK_THROW(fail(), std::runtime_error);
  BOOST_CHECK(!std::filesystem::exists(f + ".generating"));
  BOOST_CHECK(HdfFile(f).has_object("/old"));
  // Without an exception the destructor closes, and replaces the old file
  {
    HdfFileGenerating h(f);
    h.hdf_file().write_field("/new", 2.5);
  }
  BOOST_CHECK(HdfFile(f).has_object("/new"));
  BOOST_CHECK(!HdfFile(f).has_object("/old"));
}

namespace {
// Writes a file while an exception is on its way
struct WriteInDestructor {
  explicit WriteInDestructor(const std::string& F) : f(F) {}
  ~WriteInDestructor()
  {
    HdfFileGenerating h(f);
    h.hdf_file().write_field("/x", 1.5);
  }
  WriteInDestructor(const WriteInDestructor&) = delete;
  WriteInDestructor& operator=(const WriteInDestructor&) = delete;
  std::string f;
};
}

// Origin: review pass 1, S15
BOOST_AUTO_TEST_CASE(complete_file_during_exception)
{
  const std::string f = "hdf_file_generating_cleanup.h5";
  add_file_to_cleanup(f);
  auto fail = [&]() {
    WriteInDestructor w(f);
    throw std::runtime_error("on its way");
  };
  BOOST_CHECK_THROW(fail(), std::runtime_error);
  BOOST_CHECK(std::filesystem::exists(f));
}

// Origin: review pass 1, S2. HdfFile expanded the name, the rename didn't.
BOOST_AUTO_TEST_CASE(name_with_variable)
{
  add_file_to_cleanup("hdf_file_generating_var x.h5");
  setenv("REFRACTOR_GENERATING_TEST", "hdf_file_generating_var x", 1);
  {
    HdfFileGenerating h("${REFRACTOR_GENERATING_TEST}.h5");
    h.hdf_file().write_field("/x", 1.5);
    h.close();
    HdfFileGenerating h2("${REFRACTOR_GENERATING_TEST}_abandoned.h5");
    h2.hdf_file().write_field("/x", 1.5);
    h2.abandon();
  }
  BOOST_CHECK(std::filesystem::exists("hdf_file_generating_var x.h5"));
  BOOST_CHECK(!std::filesystem::exists(
      "hdf_file_generating_var x_abandoned.h5.generating"));
  unsetenv("REFRACTOR_GENERATING_TEST");
}

BOOST_AUTO_TEST_SUITE_END()
