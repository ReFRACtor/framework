#ifndef GOLDEN_ARCHIVE_H
#define GOLDEN_ARCHIVE_H
// The golden archives: committed archives that detect a change in what
// framework writes. A change in an archive is often a bug (a member
// dropped, the order of members changed, a tracking change) that a round
// trip test doesn't see, since it is symmetric. Nothing has to stay
// loadable, so a difference is not an error by itself: look at why, and
// if it is intended or harmless, regenerate the files in the same commit
// and say so in its message.
//
// The files are binary Boost archives, gzipped (.bin.gz): XML would be
// several times larger (the configuration fixtures are 11 MB binary and
// 75 MB XML). They are compared as uncompressed bytes. To explain a
// difference, the test loads the committed archive and the new one and
// writes each as XML into a temporary directory (golden_explain), so the
// first differing line and the class being written can be shown, and
// script/golden_numeric_diff.py can compare the two XML files.
//
// Binary archives depend on the platform (byte order, type sizes), so
// the files are written on Linux x86_64 (the generator records the
// platform in PLATFORM beside them) and the fresh write is compared only
// there; reading and rewriting a committed file is checked everywhere.
//
// The corpus:
//   test/unit/data/expected/golden_archive/
//     class/    one archive per entry of serialize_instances()
//               (serialize_all_instances.h) that has its own archive
//     member/   Blitz arrays of every element type, rank and storage
//               order framework serializes, and the other member types
//               (optional, rational, boost::array, vector), on their own
//     python/   shelves written through the Python bindings
//               (test/unit/serialization/write_golden_shelves.py, checked
//               by python/test/swig_shelve_test.py)
//   test/unit/data/in/configuration_fixture/*.bin.gz
//               the configuration fixtures are their own golden files:
//               each is read and rewritten, no copies are kept
//
// Paths: an archive that holds the name of a test data file or an ABSCO
// table has the directory replaced by @REFRACTOR_TEST_DATA@/ or
// @REFRACTOR_ABSCO_DIR@ (golden_normalize), so the files are the same on
// every machine. In a binary archive a string is its length (8 bytes)
// followed by its characters, so the replacement also rewrites the
// length; only strings that start with the directory are replaced.
//
// Regenerate (only for an intended change, see above):
//   ninja golden_archive_generator && ninja golden_archive_generate
// or, for some entries only (a regex on the path, e.g. "class/Pressure";
// leaves the machine dependent files alone unless they match):
//   REFRACTOR_GOLDEN_FILTER='class/Pressure.*' ninja golden_archive_generate
// The Python shelves: test/unit/serialization/write_golden_shelves.py.

#include <functional>
#include <string>
#include <vector>

namespace FullPhysics {

struct GoldenEntry {
  /// Name in messages and for the generator's filter (e.g.,
  /// "class/PressureSigma").
  std::string path;
  /// The golden file (.bin.gz).
  std::string file;
  /// Archive of a fresh instance, normalized (golden_normalize). Empty
  /// for an entry with no fresh instance (a configuration fixture).
  std::function<std::string()> write;
  /// Read a normalized archive, write the object again, normalized.
  std::function<std::string(const std::string&)> rewrite;
  /// Read a normalized binary archive and write it as XML (normalized),
  /// to explain a difference.
  std::function<std::string(const std::string&)> to_xml;
  /// Not empty: why a fresh write differs between machines. The test
  /// then only reads and rewrites the committed file.
  std::string machine_dependent;
  /// The entry needs data not every machine has (the full ABSCO
  /// tables); a missing golden file is reported, not an error.
  bool needs_optional_data = false;
};

/// The entries of one group: "member", "class" or
/// "configuration_fixture".
std::vector<GoldenEntry> golden_entries(const std::string& Group);

/// The groups the generator writes (configuration_fixture isn't one).
const std::vector<std::string>& golden_generated_groups();

/// Paths (as GoldenEntry::path) of entries that are in the table only
/// when their data is there (e.g., AbscoCoeff, with the full ABSCO
/// tables). Their golden files aren't orphans when the entry is missing.
const std::vector<std::string>& golden_optional_paths();

/// test/unit/data/expected/golden_archive/ in the source tree, with
/// trailing slash.
std::string golden_archive_dir();

/// "linux x86_64" on the platform the golden files are written on,
/// otherwise a description of this one; and whether this is it.
std::string golden_platform();
bool golden_platform_is_reference();
/// True when the LIDORT and VLIDORT maxima this build was configured with
/// are the ones the golden archives were written with (the CMake defaults).
/// An archive holding a LIDORT or VLIDORT interface class (a Fortran
/// record image) can be read only with the same maxima.
bool golden_rt_dimensions_are_reference();
/// True when reading Archive throws because it holds a Fortran record
/// image written with other RT maxima (check_fortran_record_image).
bool golden_other_rt_dimensions(const GoldenEntry& E,
                                const std::string& Archive);

/// Replace the test data and ABSCO directories at the start of the
/// strings of a binary archive by their tokens, and back.
std::string golden_normalize(const std::string& Archive);
std::string golden_denormalize(const std::string& Archive);
/// The same for XML text (a plain replacement).
std::string golden_normalize_xml(const std::string& Xml);

/// Read a gzipped file (uncompressed bytes). False if it doesn't exist.
bool golden_read(const std::string& Fname, std::string& Data);

/// Write Data gzipped to Fname, creating its directory.
void golden_write(const std::string& Fname, const std::string& Data);

/// Where two XML archives differ: line number, the class being written
/// at that point (the last class_name before it), and the two lines.
/// Empty if they are the same.
std::string golden_difference(const std::string& Expected,
                              const std::string& Got);

/// Explain why the archive Got differs from the committed Expected
/// (both binary, normalized): write both as XML into a temporary
/// directory, and return the file names and the first difference of the
/// XML.
std::string golden_explain(const GoldenEntry& E, const std::string& Expected,
                           const std::string& Got);

/// The command that regenerates the golden files, for messages.
std::string golden_generate_command();
}
#endif
