#include "unit_test_support.h"
#include "fp_logger.h"
#include "fp_exception.h"
#include <sstream>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(fp_logger, GlobalFixture)

namespace {
// Sends std::cout and std::cerr to strings while it exists, and turns the
// logger off again at the end (the GlobalFixture's state: no logger).
class CaptureOutput {
public:
  CaptureOutput()
    : old_out(std::cout.rdbuf(out.rdbuf())),
      old_err(std::cerr.rdbuf(err.rdbuf()))
  {
  }
  ~CaptureOutput() { stop(); }
  CaptureOutput(const CaptureOutput&) = delete;
  CaptureOutput& operator=(const CaptureOutput&) = delete;
  // Restore the streams (before any BOOST_CHECK: Boost's report goes to
  // std::cout)
  void stop()
  {
    if(!old_out)
      return;
    std::cout.rdbuf(old_out);
    std::cerr.rdbuf(old_err);
    old_out = old_err = nullptr;
    Logger::set_implementation(nullptr);
  }
  std::ostringstream out, err;
  std::streambuf* old_out;
  std::streambuf* old_err;
};
}

// Origin: plan FT4, bug 35. The case used to be "if(false) { ... }"
// because the logger writes to stdout and stderr; the output is now
// captured and checked. FpLogger writes DEBUG, INFO and WARNING to
// stdout and ERROR and FATAL to stderr, each with its label, and drops
// the levels above its verbosity.
BOOST_AUTO_TEST_CASE(basic)
{
  {
    CaptureOutput c;
    Logger::set_implementation(new FpLogger);
    Logger::debug() << "Hi there: " << 5 << "\n";
    Logger::info() << "Info\n";
    Logger::warning() << "Warn\n";
    Logger::error() << "Hi again\n";
    Logger::fatal() << "Fatal\n";
    c.stop();
    BOOST_CHECK_EQUAL(c.out.str(),
                      "DEBUG:   Hi there: 5\nINFO:    Info\nWARNING: Warn\n");
    BOOST_CHECK_EQUAL(c.err.str(), "ERROR:   Hi again\nFATAL:   Fatal\n");
  }
  {
    CaptureOutput c;
    Logger::set_implementation(new FpLogger(LogImp::ERROR));
    Logger::debug() << "Hi there: " << 5 << "\n";
    Logger::warning() << "Warn\n";
    Logger::error() << "Hi again\n";
    c.stop();
    BOOST_CHECK_EQUAL(c.out.str(), "");
    BOOST_CHECK_EQUAL(c.err.str(), "ERROR:   Hi again\n");
  }
  {
    // A message is written when its "\n" comes, not before
    CaptureOutput c;
    Logger::set_implementation(new FpLogger(LogImp::INFO));
    Logger::info() << "part one, ";
    std::string before_newline = c.out.str();
    Logger::info() << "part two\n";
    c.stop();
    BOOST_CHECK_EQUAL(before_newline, "");
    BOOST_CHECK_EQUAL(c.out.str(), "INFO:    part one, part two\n");
  }
}

// Origin: F0's sanitizer run (2026-12-10), bug list row 212. A level that
// isn't one of the enum's (an int from Python) is an error when the
// verbosity lets it through, and dropped when it doesn't.
BOOST_AUTO_TEST_CASE(unknown_level)
{
  FpLogger all(100);
  CHECK_THROW_EXCEPTION_CONTAINS(all.flush(static_cast<LogImp::log_level>(99)),
                                 "Unknown log level");
  CHECK_THROW_EXCEPTION_CONTAINS(all.flush(static_cast<LogImp::log_level>(-1)),
                                 "Unknown log level");
  FpLogger quiet(LogImp::DEBUG);
  BOOST_CHECK_NO_THROW(quiet.flush(static_cast<LogImp::log_level>(99)));
}

BOOST_AUTO_TEST_SUITE_END()
