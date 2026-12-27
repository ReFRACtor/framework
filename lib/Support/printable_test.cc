#include "fp_exception.h"
#include "printable.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include <format>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(printable, GlobalFixture)

class Test : public Printable<Test> {
public:
  void print(std::ostream& Os) const { Os << "Test"; }
};

class TestNewline : public Printable<TestNewline> {
public:
  void print(std::ostream& Os) const { Os << "Test\n"; }
};

BOOST_AUTO_TEST_CASE(basic_test)
{
  Test t;
  std::ostringstream os;
  os << t;
  BOOST_CHECK_EQUAL(os.str(), "Test");
  BOOST_CHECK_EQUAL(t.print_to_string(), "Test");
}

// Origin: plan FT9 step 4a, F0 step 9, bug 155
BOOST_AUTO_TEST_CASE(print_parent)
{
  // print_parent() gives print() indented by four spaces, with or
  // without a trailing newline.
  Test t;
  BOOST_CHECK_EQUAL(t.print_parent(), "    Test");
  REFRACTOR_CHECK_SNAPSHOT("print_parent", t.print_parent());
  TestNewline tn;
  BOOST_CHECK_EQUAL(tn.print_parent(), "    Test\n");
  REFRACTOR_CHECK_SNAPSHOT("print_parent_newline", tn.print_parent());
}

namespace {
// Prints one character.
class PrintOneChar : public Printable<PrintOneChar> {
public:
  void print(std::ostream& Os) const { Os << "x"; }
};
}

// A print shorter than four characters comes out whole, with nothing
// after it.
// Origin: plan FT3(b), F0 step 9, bug 194
BOOST_AUTO_TEST_CASE(print_short_text)
{
  BOOST_CHECK_EQUAL(PrintOneChar().print_to_string(), std::string("x"));
  BOOST_CHECK_EQUAL(PrintOneChar().print_parent(), std::string("    x"));
}

// std::format gives the text of "<<", with the options of a string.
// Origin: plan F1 step 6 (the skeleton's Printable)
BOOST_AUTO_TEST_CASE(format)
{
  Test t;
  BOOST_CHECK_EQUAL(std::format("{}", t), "Test");
  BOOST_CHECK_EQUAL(std::format("[{:>6}]", t), "[  Test]");
  // As an argument of an exception's message
  BOOST_CHECK_EQUAL(std::string(Exception("Bad value {}", t).what()),
                    "Bad value Test");
}

BOOST_AUTO_TEST_SUITE_END()
