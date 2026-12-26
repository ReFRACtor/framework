#ifndef GLOBAL_FIXTURE_H
#define GLOBAL_FIXTURE_H
#include <string>
#include <utility>
#include <vector>

namespace FullPhysics {
//-----------------------------------------------------------------------
/// Record that the running test case is skipped, for Reason (what is
/// missing). Prints "SKIPPED: <suite>/<case>: <reason>" to stdout at
/// once. Use it through REFRACTOR_SKIP_UNLESS (unit_test_support.h),
/// which also returns from the test case.
//-----------------------------------------------------------------------

void skip_test_case(const std::string& Reason);

//-----------------------------------------------------------------------
/// The test cases skipped so far in this run: full name ("suite/case")
/// and reason, in the order they were skipped.
//-----------------------------------------------------------------------

const std::vector<std::pair<std::string, std::string>>& skipped_test_cases();

/****************************************************************/ /**
  This is a global fixture that is available to all unit tests.
*******************************************************************/
class GlobalFixture {
public:
  GlobalFixture();
  virtual ~GlobalFixture();
  GlobalFixture(const GlobalFixture&) = delete;
  GlobalFixture& operator=(const GlobalFixture&) = delete;
  std::string input_dir() const;
  std::string test_data_dir() const;
  std::string absco_data_dir() const;
  std::string oss_run_dir() const;
  std::string oss_data_dir() const;
  void turn_on_logger() const;
  // Add file to be removed at end of unit test. Ok if file doesn't
  // actually exist (i.e., no special handling needed for error
  // conditions).
  void add_file_to_cleanup(const std::string& Fname)
  {
    cleanup_list.push_back(Fname);
  }
private:
  void set_default_value();
  std::vector<std::string> cleanup_list;
};
}
#endif
