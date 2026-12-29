#include "ascii_table_file.h"
#include "global_fixture.h"
#include "unit_test_support.h"
#include <fstream>
#include <locale>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(ascii_table_file, GlobalFixture)

BOOST_AUTO_TEST_CASE(simple)
{
  // Test that we can read a simple ascii file
  AsciiTableFile ascii_file(input_dir() + "cross_sections/no2r_97.nm");

  Array<double, 2> data(ascii_file.data());

  // Check first and last row as well as sizes
  BOOST_CHECK_EQUAL(data.rows(), 21485);
  BOOST_CHECK_EQUAL(data.cols(), 2);

  BOOST_CHECK_CLOSE(data(0, 0), 279.9995873, 1e-8);
  BOOST_CHECK_CLOSE(data(0, 1), 5.40253E-20, 1e-8);

  BOOST_CHECK_CLOSE(data(data.rows() - 1, 0), 666.7621421, 1e-8);
  BOOST_CHECK_CLOSE(data(data.rows() - 1, 1), 8.82147E-21, 1e-8);
}

BOOST_AUTO_TEST_CASE(comments)
{
  // Test that we can read a simple ascii file
  AsciiTableFile ascii_file(input_dir() +
                            "cross_sections/o3abs_brion_195_660_vacfinal.dat");

  Array<double, 2> data(ascii_file.data());

  // Check first and last row as well as sizes
  BOOST_CHECK_EQUAL(data.rows(), 46501);
  BOOST_CHECK_EQUAL(data.cols(), 4);

  BOOST_CHECK_CLOSE(data(0, 0), 195.0640, 1e-8);
  BOOST_CHECK_CLOSE(data(0, 1), 3.8231E+01, 1e-8);
  BOOST_CHECK_CLOSE(data(0, 2), 8.7657E-03, 1e-8);
  BOOST_CHECK_CLOSE(data(0, 3), 1.5841E-04, 1e-8);

  // Last row with non-zero columns 2 and 3
  BOOST_CHECK_CLOSE(data(32400, 0), 519.1445, 1e-8);
  BOOST_CHECK_CLOSE(data(32400, 1), 1.7713E-01, 1e-8);
  BOOST_CHECK_CLOSE(data(32400, 2), 5.5255E-05, 1e-8);
  BOOST_CHECK_CLOSE(data(32400, 3), 7.9594E-07, 1e-8);

  BOOST_CHECK_CLOSE(data(data.rows() - 1, 0), 660.1823, 1e-8);
  BOOST_CHECK_CLOSE(data(data.rows() - 1, 1), 2.1001E-01, 1e-8);
  BOOST_CHECK_CLOSE(data(data.rows() - 1, 2), 0, 1e-8);
  BOOST_CHECK_CLOSE(data(data.rows() - 1, 3), 0, 1e-8);
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(print)
{
  AsciiTableFile ascii_file(input_dir() + "cross_sections/no2r_97.nm");
  std::string s = ascii_file.print_to_string();
  BOOST_CHECK(s.contains("AsciiTableFile"));
  BOOST_CHECK(s.contains("21485 x 2"));
}

// Origin: review pass 1, S25
BOOST_AUTO_TEST_CASE(comments_and_errors)
{
  add_file_to_cleanup("ascii_table_file.txt");
  auto write = [](const std::string& s) {
    std::ofstream("ascii_table_file.txt") << s;
  };
  write("# header\n\n1.5 2 # a comment\n  3 4\n");
  Array<double, 2> expect(2, 2);
  expect = 1.5, 2, 3, 4;
  BOOST_CHECK_MATRIX_CLOSE(AsciiTableFile("ascii_table_file.txt").data(),
                           expect);
  // More numbers than the first row has, fewer, and something else
  write("1 2\n3 4 5\n");
  CHECK_THROW_EXCEPTION_CONTAINS(AsciiTableFile("ascii_table_file.txt"),
                                 "the line '3 4 5' has 3 numbers");
  write("1 2\n3\n");
  CHECK_THROW_EXCEPTION_CONTAINS(AsciiTableFile("ascii_table_file.txt"),
                                 "the line '3' has 1 numbers");
  write("1 2\n3 x\n");
  CHECK_THROW_EXCEPTION_CONTAINS(AsciiTableFile("ascii_table_file.txt"),
                                 "isn't a number");
  CHECK_THROW_EXCEPTION_CONTAINS(AsciiTableFile("ascii_table_no_such_file.txt"),
                                 "Trouble opening the file");
}

// Origin: review pass 1, S25. This read on until the counter overflowed, and
// gave an empty table.
BOOST_AUTO_TEST_CASE(skip_rows)
{
  add_file_to_cleanup("ascii_table_file_skip.txt");
  std::ofstream("ascii_table_file_skip.txt") << "a b\n1 2\n3 4\n";
  Array<double, 2> expect(2, 2);
  expect = 1, 2, 3, 4;
  BOOST_CHECK_MATRIX_CLOSE(
      AsciiTableFile("ascii_table_file_skip.txt", 1).data(), expect);
}

BOOST_AUTO_TEST_SUITE_END()
