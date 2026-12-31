// Writes the golden archives (lib/Implementation/golden_archive.h, binary
// .bin.gz files) into a directory, normally the source tree's
// test/unit/data/expected/golden_archive ("ninja golden_archive_generate"
// does that), and PLATFORM there, the platform they were written on (the
// fresh write test compares only on Linux x86_64). Run it only for an
// intended change of an archive, and commit the files with the change; the
// test suite golden_archive compares with them. The configuration fixtures
// are their own golden files and aren't written here.
//
//   golden_archive_generator <output directory> [<regex>]
//
// With a regex (or REFRACTOR_GOLDEN_FILTER set), only the entries whose
// path (e.g. "class/PressureSigma", "member/blitz_double_2d") matches it
// (std::regex_search) are written. Writing everything also rewrites the
// machine dependent entries with this machine's numbers, which shows up as
// changes in the last digits; regenerate only what changed when that
// noise isn't wanted (the XML the golden_archive test writes on a
// difference, with script/golden_numeric_diff.py, tells the two apart).
//
// A file that differs from the new archive only in the header's version of
// Boost's archive library (archive_test_support.h) is left alone.
//
// The program is the objects of test_all (the serialize_instances table
// and the configuration fixture helpers live there) with this main in
// place of Boost.Test's. Boost.Test is compiled in, as in test_all.cc,
// because the table's value checks use its macros; they don't run here.

#define BOOST_TEST_NO_MAIN
#define BOOST_TEST_ALTERNATIVE_INIT_API
#include <boost/test/included/unit_test.hpp>
#include "global_fixture.h"
#include "golden_archive.h"
#include "archive_test_support.h"
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iostream>
#include <regex>
#include <string>

using namespace FullPhysics;

int main(int Argc, char* Argv[])
{
  if(Argc < 2 || Argc > 3) {
    std::cerr << "Usage: " << Argv[0] << " <output directory> [<regex>]\n";
    return 2;
  }
  std::string outdir = Argv[1];
  if(outdir.empty() || outdir.back() != '/')
    outdir += "/";
  std::string filter;
  if(Argc == 3)
    filter = Argv[2];
  else if(const char* f = std::getenv("REFRACTOR_GOLDEN_FILTER"))
    filter = f;
  std::regex re(filter.empty() ? std::string(".*") : filter);
  // Sets the defaults of abs_top_srcdir, abscodir, ... as test_all does,
  // and turns on the floating point exceptions the tests run with.
  GlobalFixture fixture;
  if(!golden_platform_is_reference())
    std::cerr << "Warning: the golden archives are compared on Linux x86_64 "
                 "only; this is "
              << golden_platform() << std::endl;
  int nwritten = 0, nsame = 0, nfail = 0;
  for(const auto& g : golden_generated_groups())
    for(const auto& e : golden_entries(g)) {
      if(!std::regex_search(e.path, re))
        continue;
      try {
        std::string f = outdir + e.path + ".bin.gz";
        const std::string a = e.write();
        std::string old;
        if(golden_read(f, old) && same_archive(a, old)) {
          ++nsame;
          continue;
        }
        golden_write(f, a);
        std::cout << f;
        if(!e.machine_dependent.empty())
          std::cout << "  (machine dependent: " << e.machine_dependent << ")";
        std::cout << std::endl;
        ++nwritten;
      } catch(const std::exception& ex) {
        std::cerr << "Writing " << e.path << " failed: " << ex.what()
                  << std::endl;
        ++nfail;
      }
    }
  {
    std::ofstream p(outdir + "PLATFORM");
    p << golden_platform() << "\n";
  }
  std::cout << "Wrote " << nwritten << " golden archives to " << outdir
            << ", left " << nsame << " unchanged";
  if(nfail > 0)
    std::cout << ", " << nfail << " failed";
  std::cout << ". Check git status and git diff (new files to add, "
               "removed entries to delete: golden_archive/no_orphan_files "
               "lists them)."
            << std::endl;
  return nfail > 0 ? 1 : 0;
}
