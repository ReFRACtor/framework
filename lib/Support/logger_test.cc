#include "fp_exception.h"
#include "logger.h"
#include "unit_test_support.h"
#include <iostream>
#include <utility>
using namespace FullPhysics;

class LogImpTest : public LogImp {
public:
  void flush([[maybe_unused]] log_level l) override
  {
    res = os.str();
    os.str("");
  }
  std::ostream* stream() override { return nullptr; }
  std::string res;
};
BOOST_FIXTURE_TEST_SUITE(logger_test, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic_test)
{
  boost::shared_ptr<LogImpTest> i(new LogImpTest);
  Logger::set_implementation(i);
  Logger::debug() << "Hi " << "there";
  BOOST_CHECK_EQUAL(i->res, "");
  Logger::debug() << "\n";
  BOOST_CHECK_EQUAL(i->res, "Hi there\n");
  Logger::debug() << "Blah " << 5 << "\n";
  BOOST_CHECK_EQUAL(i->res, "Blah 5\n");
}

// Origin: plan FT9 step 4a
extern "C" {
void lg_write_log_wrap(const int* level, const char* s, const int* s_len);
}

BOOST_AUTO_TEST_CASE(timer_and_fortran_wrapper)
{
  boost::shared_ptr<LogImpTest> i(new LogImpTest);
  Logger::set_implementation(i);
  Logger::create_timer("logger timer");
  int level = std::to_underlying(LogImp::INFO);
  const char* msg = "from fortran";
  int len = 12;
  lg_write_log_wrap(&level, msg, &len);
  BOOST_CHECK_EQUAL(i->res, "from fortran\n");
  level = std::to_underlying(LogImp::FATAL);
  CHECK_THROW_EXCEPTION_CONTAINS(lg_write_log_wrap(&level, msg, &len),
                                 "from fortran");
}

BOOST_AUTO_TEST_SUITE_END()
