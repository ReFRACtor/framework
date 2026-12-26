#include "hdf_file_generating.h"
#include "unit_test_support.h"
#include <sys/stat.h>
#include <unistd.h>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(hdf_file_generating, GlobalFixture)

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
    BOOST_CHECK_THROW(h.close(), Exception);
    h.abandon();
  }
  // The destructor can't throw, the process would end
  // Origin: develop_2_0 bug 233
  {
    HdfFileGenerating h("hdf_file_generating_dir");
    h.hdf_file().write_field("/Value", 1.5);
  }
  rmdir("hdf_file_generating_dir/sub");
  rmdir("hdf_file_generating_dir");
}

BOOST_AUTO_TEST_SUITE_END()
