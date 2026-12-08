#include "printable.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(printable, GlobalFixture)

class Test : public Printable<Test> {
public:
  void print(std::ostream& Os) const {Os << "Test";}
};

class TestNewline : public Printable<TestNewline> {
public:
  void print(std::ostream& Os) const {Os << "Test\n";}
};

BOOST_AUTO_TEST_CASE(basic_test)
{
  Test t;
  std::ostringstream os;
  os << t;
  BOOST_CHECK_EQUAL(os.str(), "Test");
  BOOST_CHECK_EQUAL(t.print_to_string(), "Test");
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(print_parent)
{
  Test t;
  // bug 155: print_parent() returns "blah", the initial string of
  // its buffer, whatever print() writes, with or without a trailing
  // newline: the OstreamPad (a boost filtering stream) is flushed only
  // when it is destroyed, after os.str() is taken (printable.h,
  // print_parent). The snapshots keep today's value.
  REFRACTOR_CHECK_SNAPSHOT("print_parent", t.print_parent());
  TestNewline tn;
  REFRACTOR_CHECK_SNAPSHOT("print_parent_newline", tn.print_parent());
}

BOOST_AUTO_TEST_SUITE_END()
