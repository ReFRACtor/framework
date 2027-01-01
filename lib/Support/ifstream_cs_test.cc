#include "ifstream_cs.h"
#include "locale_test_support.h"
#include "unit_test_support.h"
#include <cstdio>
#include <fstream>
#include <iostream>
#include <vector>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(ifstream_cs, GlobalFixture)
BOOST_AUTO_TEST_CASE(basic_test)
{
  IfstreamCs in(test_data_dir() + "in/ifstream/ifstream_cs_test.txt");
  int i;
  in >> i;
  BOOST_CHECK_EQUAL(i, 1);
  in >> i;
  BOOST_CHECK_EQUAL(i, 5);
}

BOOST_AUTO_TEST_CASE(compressed_test)
{
  IfstreamCs in(test_data_dir() +
                "in/ifstream/ifstream_cs_test.compressed.txt.gz");
  int i;
  in >> i;
  BOOST_CHECK_EQUAL(i, 1);
  in >> i;
  BOOST_CHECK_EQUAL(i, 5);
}

// Origin: F0 step 3 (boost::regex to the standard library). The comment
// start is plain text, not a regular expression: "." strips from the
// first "." only, and "*" is allowed. A comment on a last line without a
// newline is stripped too.
BOOST_AUTO_TEST_CASE(comment_start_is_plain_text)
{
  std::string fname = "ifstream_cs_plain_text_test.txt";
  {
    std::ofstream out(fname);
    out << "1 . 2 3\n. a whole comment line\n4 5 .6\n7.8";
  }
  IfstreamCs in(fname, ".");
  std::vector<int> v;
  int i;
  while(in >> i)
    v.push_back(i);
  BOOST_CHECK_EQUAL(v.size(), 4u);
  if(v.size() == 4u) {
    BOOST_CHECK_EQUAL(v[0], 1);
    BOOST_CHECK_EQUAL(v[1], 4);
    BOOST_CHECK_EQUAL(v[2], 5);
    BOOST_CHECK_EQUAL(v[3], 7);
  }
  {
    std::ofstream out(fname);
    out << "1 2 ** 3\n4\n";
  }
  IfstreamCs in2(fname, "**");
  v.clear();
  while(in2 >> i)
    v.push_back(i);
  BOOST_CHECK_EQUAL(v.size(), 3u);
  std::remove(fname.c_str());
}

// Origin: bug hunt round 1, bug list row 330
BOOST_AUTO_TEST_CASE(decimal_comma_locale)
{
  // A data file is read the same whatever the program's locale is
  std::string fname = "ifstream_cs_decimal_comma_test.txt";
  {
    std::ofstream out(fname);
    out << "1.5 1234.25 # comment\n-2.5e-3\n";
  }
  {
    const DecimalCommaLocale comma;
    IfstreamCs in(fname);
    double a = 0, b = 0, c = 0;
    in >> a >> b >> c;
    BOOST_CHECK(in);
    BOOST_CHECK_EQUAL(a, 1.5);
    BOOST_CHECK_EQUAL(b, 1234.25);
    BOOST_CHECK_EQUAL(c, -2.5e-3);
  }
  std::remove(fname.c_str());
}

BOOST_AUTO_TEST_SUITE_END()
