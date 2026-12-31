// The golden archive tests (golden_archive.h has what the corpus holds and
// why a difference is something to look at, not necessarily an error):
//   fresh_write        each entry written now is byte for byte its
//                      committed .bin.gz (uncompressed bytes compared);
//   rewrite_identical  each committed file read and written again gives
//                      the same bytes.
// "The same" leaves out one number, the version of Boost's archive library
// in the header, which a new Boost release may raise
// (archive_test_support.h).
// The configuration fixtures (golden_archive_fixture) are their own golden
// files and only have the rewrite check.
//
// The golden files are binary archives (for size), written on Linux x86_64
// (the generator records it in golden_archive/PLATFORM). Binary archives
// depend on the platform, so fresh_write compares only there and is
// skipped elsewhere; rewrite_identical runs everywhere.
//
// On a difference, the committed archive and the new one are each loaded
// and written as XML into a temporary directory (both paths are in the
// failure message, with the first differing XML line and the class being
// written there); script/golden_numeric_diff.py compares the two files
// number by number. If the committed one no longer loads, that is said
// and only the new one's XML is written.
//
// When a change of an archive is intended (or harmless), regenerate the
// golden files in the same commit and say so in its message:
//   ninja golden_archive_generator && ninja golden_archive_generate
// (REFRACTOR_GOLDEN_FILTER='<regex on the path>' regenerates only those).
//
// Entries marked machine dependent (SerializeInstance::
// fresh_write_machine_dependent: LAPACK factorizations, optical properties
// computed at construction, Fortran record images) skip the fresh write
// comparison; their committed file is still read and rewritten.
#include "golden_archive.h"
#include "archive_test_support.h"
#include "pressure_sigma.h"
#include "serialize_function.h"
#include "unit_test_support.h"
#include "expected_failure_support.h"
#include <filesystem>
#include <set>

using namespace FullPhysics;

namespace {
// In a build whose LIDORT or VLIDORT maxima aren't the golden archives'
// (the multiview and coverage builds), an archive holding a Fortran
// record image of those codes can't be read (handoff question 66,
// option (a)): such an entry is skipped there, with a message. In the
// reference build nothing is skipped this way.
bool skip_other_rt_dimensions(const GoldenEntry& E, const std::string& Golden)
{
  if(golden_rt_dimensions_are_reference() ||
     !golden_other_rt_dimensions(E, Golden))
    return false;
  BOOST_TEST_MESSAGE("Skipping "
                     << E.path
                     << ": it holds a LIDORT or VLIDORT "
                        "record image written with the reference maxima, which "
                        "this build's can't read");
  return true;
}

void check_fresh_write(const std::string& Group)
{
  int n = 0, nskip = 0;
  for(const auto& e : golden_entries(Group)) {
    BOOST_TEST_CHECKPOINT("golden fresh write " << e.path);
    std::string golden;
    if(!golden_read(e.file, golden)) {
      if(e.needs_optional_data)
        BOOST_TEST_MESSAGE("No golden archive for "
                           << e.path
                           << " (needs data not every machine has; "
                              "generate it where the data is)");
      else
        BOOST_ERROR("No golden archive " << e.file << ". For a new entry, run "
                                         << golden_generate_command());
      continue;
    }
    if(!e.machine_dependent.empty()) {
      ++nskip;
      continue;
    }
    if(skip_other_rt_dimensions(e, golden))
      continue;
    try {
      std::string a = e.write();
      bool same = same_archive(a, golden);
      BOOST_CHECK_MESSAGE(
          same, "Archive of "
                    << e.path << " differs from " << e.file << ":\n"
                    << (same ? std::string() : golden_explain(e, golden, a))
                    << "\nIf the change is intended, run "
                    << golden_generate_command()
                    << " and say so in the commit message.");
      ++n;
    } catch(const std::exception& ex) {
      BOOST_ERROR("Writing " << e.path << " threw: " << ex.what());
    }
  }
  BOOST_TEST_MESSAGE(Group << ": " << n << " compared, " << nskip
                           << " machine dependent");
  BOOST_CHECK(n > 0);
}

void check_rewrite(const std::string& Group)
{
  int n = 0;
  for(const auto& e : golden_entries(Group)) {
    BOOST_TEST_CHECKPOINT("golden rewrite " << e.path);
    std::string golden;
    // A missing file is fresh_write's error
    if(!golden_read(e.file, golden))
      continue;
    if(skip_other_rt_dimensions(e, golden))
      continue;
    try {
      std::string a = e.rewrite(golden);
      bool same = same_archive(a, golden);
      BOOST_CHECK_MESSAGE(
          same, "Reading and writing "
                    << e.file << " again gives other bytes:\n"
                    << (same ? std::string() : golden_explain(e, golden, a)));
      ++n;
    } catch(const std::exception& ex) {
      BOOST_ERROR("Rewriting " << e.file << " threw: " << ex.what());
    }
  }
  BOOST_CHECK(n > 0);
}
}

BOOST_FIXTURE_TEST_SUITE(golden_archive, GlobalFixture)

// The comparison the other cases use leaves out the header's version of
// Boost's archive library, and nothing else.
// Origin: plan F3, 2026-12-31 (cxx-python-skeleton's test)
BOOST_AUTO_TEST_CASE(archive_version_ignored)
{
  auto xml = [](const std::string& Version, const std::string& Class_version) {
    return "<boost_serialization signature=\"serialization::archive\" "
           "version=\"" +
           Version + "\">\n<value class_id=\"0\" version=\"" + Class_version +
           "\">\n";
  };
  BOOST_CHECK(same_archive(xml("20", "1"), xml("21", "1")));
  BOOST_CHECK(same_archive(xml("20", "1"), xml("100", "1")));
  BOOST_CHECK(!same_archive(xml("20", "1"), xml("20", "2")));
  BOOST_CHECK(!same_archive(xml("20", "1"), xml("21", "2")));

  auto binary = [](char Version, char Data) {
    std::string r(8, '\0');
    r[0] = 22;
    r += "serialization::archive";
    r += Version;
    r += '\0';
    r += Data;
    return r;
  };
  BOOST_CHECK(same_archive(binary(20, 'a'), binary(21, 'a')));
  BOOST_CHECK(!same_archive(binary(20, 'a'), binary(20, 'b')));
  BOOST_CHECK(!same_archive("a", "b"));

  // The headers this Boost writes are the ones recognized
  blitz::Array<double, 1> a(1), b(1);
  a = 0;
  b = 1;
  auto p = boost::make_shared<PressureSigma>(a, b, 10);
  std::string s = serialize_write_string(p);
  BOOST_CHECK(without_archive_version(s) != s);
  s = serialize_write_binary(p);
  BOOST_CHECK(without_archive_version(s) != s);
}

// Origin: plan F0 step 6
BOOST_AUTO_TEST_CASE(fresh_write)
{
  REFRACTOR_SKIP_UNLESS(
      golden_platform_is_reference(),
      "binary golden archives are compared on Linux x86_64 only");
  check_fresh_write("member");
  check_fresh_write("class");
}

// Origin: plan F0 step 6
BOOST_AUTO_TEST_CASE(rewrite_identical)
{
  check_rewrite("member");
  check_rewrite("class");
}

// Golden files that no entry writes (a class removed or renamed, an entry
// that got a known_round_trip_bug or a round_trip_in): delete them, or
// they are never checked again.
// Origin: plan F0 step 6
BOOST_AUTO_TEST_CASE(no_orphan_files)
{
  std::set<std::string> files;
  for(const auto& g : golden_generated_groups())
    for(const auto& e : golden_entries(g))
      files.insert(e.file);
  for(const auto& p : golden_optional_paths())
    files.insert(golden_archive_dir() + p + ".bin.gz");
  int n = 0;
  for(const auto& g : golden_generated_groups()) {
    std::filesystem::path dir = golden_archive_dir() + g;
    if(!std::filesystem::exists(dir))
      continue;
    for(const auto& f : std::filesystem::directory_iterator(dir)) {
      std::string name =
          golden_archive_dir() + g + "/" + f.path().filename().string();
      BOOST_CHECK_MESSAGE(
          files.count(name),
          "Golden archive "
              << name
              << " has no entry "
                 "(golden_archive.cc, serialize_all_instances*.cc)");
      ++n;
    }
  }
  BOOST_CHECK(n > 0);
}

// Origin: F0 step 9a, bug 189 (ruling (e), 2026-12-11): archives written
// before then have a null entry in an observer list for each observer
// that wasn't in the archive; these entries are no longer written.
// in/serialization/pressure_sigma_null_observer_entries.bin.gz is the
// golden file class/PressureSigma as it was committed before: it still
// reads, and written again it is the golden file of now.
BOOST_AUTO_TEST_CASE(archive_with_null_observer_entries_reads)
{
  std::string old;
  BOOST_REQUIRE(golden_read(
      test_data_dir() +
          "in/serialization/pressure_sigma_null_observer_entries.bin.gz",
      old));
  int n = 0;
  for(const auto& e : golden_entries("class")) {
    if(e.path != "class/PressureSigma")
      continue;
    ++n;
    std::string golden;
    BOOST_REQUIRE(golden_read(e.file, golden));
    BOOST_CHECK(old != golden);
    BOOST_CHECK(old.size() > golden.size());
    std::string a = e.rewrite(old);
    const bool same = same_archive(a, golden);
    BOOST_CHECK_MESSAGE(
        same, "The old archive written again differs from "
                  << e.file << ":\n"
                  << (same ? std::string() : golden_explain(e, golden, a)));
  }
  BOOST_CHECK_EQUAL(n, 1);
}

BOOST_AUTO_TEST_SUITE_END()

// The configuration fixtures, each read and written again: a suite of its
// own, since each is 11 MB of archive and ctest runs the suites in
// parallel.
BOOST_FIXTURE_TEST_SUITE(golden_archive_fixture, GlobalFixture)

// Each fixture is read and written again: the XML of the two must be the
// same, and so must the bytes. Until 2026-12-18 the committed fixtures
// were the ones written in 2022 by an older Boost (archive version 18; 20
// now), which numbered classes and objects differently, so all 8 rewrote
// to other bytes and known_byte_differences was 8. Since they were
// regenerated by test/unit/serialization/serialize_config_fixtures.py
// (handoff question 52) each rewrites byte for byte. When a class
// version is raised they don't until they are regenerated.
// Origin: plan F0 step 6; F1 "Before starting", handoff question 52
BOOST_AUTO_TEST_CASE(rewrite_same_content)
{
  const int known_byte_differences = 0;
  int n = 0, byte_differences = 0;
  for(const auto& e : golden_entries("configuration_fixture")) {
    BOOST_TEST_CHECKPOINT("golden rewrite " << e.path);
    std::string golden;
    if(!golden_read(e.file, golden)) {
      BOOST_ERROR("Configuration fixture " << e.file << " is missing");
      continue;
    }
    try {
      std::string a = e.rewrite(golden);
      ++n;
      if(same_archive(a, golden))
        continue;
      ++byte_differences;
      std::string d = golden_difference(e.to_xml(golden), e.to_xml(a));
      BOOST_CHECK_MESSAGE(
          d.empty(),
          "Reading and writing "
              << e.file << " again changes what it holds:\n"
              << (d.empty() ? std::string() : golden_explain(e, golden, a)));
    } catch(const std::exception& ex) {
      BOOST_ERROR("Rewriting " << e.file << " threw: " << ex.what());
    }
  }
  BOOST_CHECK_EQUAL(n, 8);
  BOOST_CHECK_MESSAGE(byte_differences == known_byte_differences,
                      byte_differences
                          << " configuration fixtures rewrite to "
                             "other bytes, "
                          << known_byte_differences
                          << " expected "
                             "(the ones written by the older Boost): update "
                             "known_byte_differences");
}

// A configuration fixture as it was before the archives of 2.0 changed (the
// state vector's, the components' part of the state, the RT's settings): it
// still reads, and nothing is lost when it is written again.
// Origin: plan Phase FD, 2026-12-29
BOOST_AUTO_TEST_CASE(fixture_from_before_reads)
{
  std::string old;
  BOOST_REQUIRE(golden_read(
      test_data_dir() +
          "in/serialization/lambertian_example_config_2026_12.bin.gz",
      old));
  int n = 0;
  for(const auto& e : golden_entries("configuration_fixture")) {
    if(!e.file.contains("/lambertian_example_config."))
      continue;
    ++n;
    const std::string a = e.rewrite(old);
    BOOST_CHECK(a != old);
    BOOST_CHECK(golden_difference(e.to_xml(old), e.to_xml(a)).empty());
  }
  BOOST_CHECK_EQUAL(n, 1);
}

BOOST_AUTO_TEST_SUITE_END()
