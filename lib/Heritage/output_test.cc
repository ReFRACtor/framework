#include "unit_test_support.h"
#include "output.h"
#include "observer_count_test_support.h"
#include "snapshot_test_support.h"
#include "fp_exception.h"

using namespace FullPhysics;

class OutputTest : public Output {
public:
  std::map<std::string, int> val;
protected:
  void start_write() override {}
  void end_write() override {}
  void write_data(const std::string& Dataset_name, int Val) override
  {
    val[Dataset_name] = Val;
  }
  void write_data([[maybe_unused]] const std::string& Dataset_name,
                  [[maybe_unused]] const std::string& Val) override
  {
  }
  void write_data([[maybe_unused]] const std::string& Dataset_name,
                  [[maybe_unused]] const char* Val) override
  {
  }
  void write_data([[maybe_unused]] const std::string& Dataset_name,
                  [[maybe_unused]] int64_t Val) override
  {
  }
  void write_data([[maybe_unused]] const std::string& Dataset_name,
                  [[maybe_unused]] double Val) override
  {
  }
  void write_data([[maybe_unused]] const std::string& Dataset_name,
                  [[maybe_unused]] const blitz::Array<int, 1>& Val) override
  {
  }
  void
  write_data([[maybe_unused]] const std::string& Dataset_name,
             [[maybe_unused]] const blitz::Array<std::string, 1>& Val) override
  {
  }
  void
  write_data([[maybe_unused]] const std::string& Dataset_name,
             [[maybe_unused]] const blitz::Array<const char*, 1>& Val) override
  {
  }
  void write_data([[maybe_unused]] const std::string& Dataset_name,
                  [[maybe_unused]] const blitz::Array<double, 1>& Val) override
  {
  }
  void write_data([[maybe_unused]] const std::string& Dataset_name,
                  [[maybe_unused]] const blitz::Array<int, 2>& Val) override
  {
  }
  void
  write_data([[maybe_unused]] const std::string& Dataset_name,
             [[maybe_unused]] const blitz::Array<std::string, 2>& Val) override
  {
  }
  void
  write_data([[maybe_unused]] const std::string& Dataset_name,
             [[maybe_unused]] const blitz::Array<const char*, 2>& Val) override
  {
  }
  void write_data([[maybe_unused]] const std::string& Dataset_name,
                  [[maybe_unused]] const blitz::Array<double, 2>& Val) override
  {
  }
  void write_data([[maybe_unused]] const std::string& Dataset_name,
                  [[maybe_unused]] const blitz::Array<int, 3>& Val) override
  {
  }
  void
  write_data([[maybe_unused]] const std::string& Dataset_name,
             [[maybe_unused]] const blitz::Array<std::string, 3>& Val) override
  {
  }
  void
  write_data([[maybe_unused]] const std::string& Dataset_name,
             [[maybe_unused]] const blitz::Array<const char*, 3>& Val) override
  {
  }
  void write_data([[maybe_unused]] const std::string& Dataset_name,
                  [[maybe_unused]] const blitz::Array<double, 3>& Val) override
  {
  }
};

// An OutputTemplate whose write_data_t records what it was called with.
class OutputRecord : public OutputTemplate<OutputRecord> {
public:
  std::vector<std::string> calls;
  // Call each of the write_data overloads of OutputTemplate.
  void call_all()
  {
    blitz::Array<int, 1> i1(2);
    blitz::Array<std::string, 1> s1(2);
    blitz::Array<const char*, 1> c1(2);
    blitz::Array<double, 1> d1(2);
    blitz::Array<int, 2> i2(2, 2);
    blitz::Array<std::string, 2> s2(2, 2);
    blitz::Array<const char*, 2> c2(2, 2);
    blitz::Array<double, 2> d2(2, 2);
    blitz::Array<int, 3> i3(2, 2, 2);
    blitz::Array<std::string, 3> s3(2, 2, 2);
    blitz::Array<const char*, 3> c3(2, 2, 2);
    blitz::Array<double, 3> d3(2, 2, 2);
    write_data("int", 1);
    write_data("int64", int64_t(2));
    write_data("double", 3.0);
    write_data("string", std::string("a"));
    write_data("cstring", "b");
    write_data("int1", i1);
    write_data("string1", s1);
    write_data("cstring1", c1);
    write_data("double1", d1);
    write_data("int2", i2);
    write_data("string2", s2);
    write_data("cstring2", c2);
    write_data("double2", d2);
    write_data("int3", i3);
    write_data("string3", s3);
    write_data("cstring3", c3);
    write_data("double3", d3);
  }
  template<class V> void write_data_t(const std::string& Name, const V&)
  {
    calls.push_back(Name);
  }
  void start_write() override {}
  void end_write() override {}
  void default_end_because_of_error() { Output::end_because_of_error(); }
};

class OutputDoubleTest : public OutputDouble {
public:
  double f() const override { return 2.5; }
};

class OutputBlitz1dTest : public OutputBlitz1d {
public:
  blitz::Array<double, 1> f() const override
  {
    blitz::Array<double, 1> r(2);
    r = 1.0, 2.0;
    return r;
  }
};

class OutputBlitz2dTest : public OutputBlitz2d {
public:
  blitz::Array<double, 2> f() const override
  {
    blitz::Array<double, 2> r(1, 2);
    r = 1.0, 2.0;
    return r;
  }
};

class CalcData {
public:
  explicit CalcData(int D) : d(D) {}
  int d_val() const { return d; }
private:
  int d;
};

BOOST_FIXTURE_TEST_SUITE(output, GlobalFixture)

BOOST_AUTO_TEST_CASE(read)
{
  OutputTest ot;
  add_file_to_cleanup("out.h5");
  boost::shared_ptr<CalcData> c1(new CalcData(1));
  boost::shared_ptr<CalcData> c2(new CalcData(2));
  ot.register_data_source("C1", &CalcData::d_val, c1);
  ot.register_data_source("C2", &CalcData::d_val, c2);
  ot.write();
  BOOST_CHECK_EQUAL(ot.val["C1"], 1);
  BOOST_CHECK_EQUAL(ot.val["C2"], 2);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(defaults)
{
  OutputRecord ot;
  BOOST_CHECK_EQUAL(base_print<Output>(ot), "Output");
  // Does nothing, and doesn't throw
  ot.default_end_because_of_error();
  BOOST_CHECK_EQUAL(ot.calls.size(), 0u);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(output_template)
{
  OutputRecord o;
  o.call_all();
  BOOST_CHECK_EQUAL(o.calls.size(), 17u);
  BOOST_CHECK_EQUAL(o.calls.front(), "int");
  BOOST_CHECK_EQUAL(o.calls.back(), "double3");
  OutputDoubleTest d;
  BOOST_CHECK_CLOSE(d.f(), 2.5, 1e-12);
  OutputBlitz1dTest b1;
  BOOST_CHECK_EQUAL(b1.f().rows(), 2);
  OutputBlitz2dTest b2;
  BOOST_CHECK_EQUAL(b2.f().cols(), 2);
}

// A data source of a type without a write_data (bool, float) was left out
// of the file without a word. It doesn't compile now.
// Origin: review pass 1, I13
BOOST_AUTO_TEST_CASE(supported_types)
{
  static_assert(Output::is_supported_type<int>());
  static_assert(Output::is_supported_type<int64_t>());
  static_assert(Output::is_supported_type<double>());
  static_assert(Output::is_supported_type<std::string>());
  static_assert(Output::is_supported_type<const char*>());
  static_assert(Output::is_supported_type<blitz::Array<double, 3>>());
  static_assert(Output::is_supported_type<blitz::Array<std::string, 1>>());
  static_assert(!Output::is_supported_type<bool>());
  static_assert(!Output::is_supported_type<float>());
  static_assert(!Output::is_supported_type<blitz::Array<int64_t, 1>>());
  static_assert(!Output::is_supported_type<blitz::Array<double, 4>>());
  BOOST_CHECK(!Output::is_supported_type<bool>());
}

// Origin: review pass 1, I24
BOOST_AUTO_TEST_CASE(level_pad_sizes)
{
  using blitz::Array;
  Array<double, 1> d(3);
  d = 1, 2, 3;
  Array<double, 2> d2(2, 3);
  d2 = 1, 2, 3, 4, 5, 6;
  auto f = [d] { return d; };
  auto f2 = [d2] { return d2; };
  Array<double, 1> p(LevelPad<double>(f, -1, 4)());
  BOOST_CHECK_EQUAL(p(2), 3);
  BOOST_CHECK_EQUAL(p(3), -1);
  Array<double, 2> p2(LevelPad2<double>(f2, -1, 4)());
  BOOST_CHECK_EQUAL(p2(1, 2), 6);
  BOOST_CHECK_EQUAL(p2(2, 0), -1);
  BOOST_CHECK_EQUAL(p2(0, 3), -1);
  CHECK_THROW_EXCEPTION_CONTAINS(LevelPad<double>(f, -1, 2)(),
                                 "more than the full size 2");
  CHECK_THROW_EXCEPTION_CONTAINS(LevelPad2<double>(f2, -1, 2)(),
                                 "2 x 3 levels, more than the full size 2");
}

BOOST_AUTO_TEST_SUITE_END()
