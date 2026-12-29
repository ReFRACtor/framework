#include "unit_test_support.h"
#include "hdf_file.h"
#include "fp_exception.h"
#include "fp_serialize_support.h"
#if defined(__GLIBC__)
#include <malloc.h>
#include <cstdlib>
#include <filesystem>
#endif

using namespace FullPhysics;
using namespace blitz;

namespace {
// The bytes in use in malloc's main arena, or -1 where that can't be
// measured: without glibc, and under AddressSanitizer (whose malloc
// mallinfo doesn't see; LeakSanitizer checks for leaks there).
long heap_in_use()
{
#if defined(__GLIBC__) && !defined(__SANITIZE_ADDRESS__)
#if __GLIBC_PREREQ(2, 33)
  return static_cast<long>(mallinfo2().uordblks);
#else
  return static_cast<long>(mallinfo().uordblks);
#endif
#else
  return -1;
#endif
}
}

BOOST_FIXTURE_TEST_SUITE(hdf_file, GlobalFixture)

BOOST_AUTO_TEST_CASE(read)
{
  BOOST_CHECK(
      HdfFile::is_hdf(test_data_dir() + "in/common/l1b_example_data.h5"));
  BOOST_CHECK(!HdfFile::is_hdf(test_data_dir() + "in/solver/connor_converged"));
  HdfFile h(test_data_dir() + "in/common/l1b_example_data.h5");
  BOOST_CHECK(h.has_object("/Level1b/stokes_coefficient"));
  BOOST_CHECK(!h.has_object("/Level1b/fake_field"));
  Array<double, 2> st_expect(3, 4);
  st_expect = 0.5, 0.499993, -0.00268922, 0, 0.5, 0.499993, -0.00269793, 0, 0.5,
  0.499993, -0.0025686, 0;
  Array<double, 3> st = h.read_field<double, 3>("/Level1b/stokes_coefficient");
  Array<double, 2> stsub = st(0, Range::all(), Range::all());
  BOOST_CHECK_MATRIX_CLOSE_TOL(stsub, st_expect, 1e-5);
  TinyVector<int, 3> start, size;
  start = 0, 0, 0;
  size = 1, st.cols(), st.extent(thirdDim);
  Array<double, 3> st2 =
      h.read_field<double, 3>("/Level1b/stokes_coefficient", start, size);
  BOOST_CHECK_EQUAL(st2.rows(), 1);
  BOOST_CHECK_EQUAL(st2.cols(), 3);
  BOOST_CHECK_EQUAL(st2.extent(thirdDim), 4);
  Array<double, 2> stsub2 = st2(0, Range::all(), Range::all());
  BOOST_CHECK_MATRIX_CLOSE_TOL(stsub2, st_expect, 1e-5);

  BOOST_CHECK_EQUAL(h.read_attribute<std::string>("Level1b/altitude/Units"),
                    "Meters");

  ArrayWithUnit<double, 2> alt =
      h.read_field_with_unit<double, 2>("/Level1b/altitude");
  BOOST_CHECK(alt.units.is_commensurate(units::m));
}

BOOST_AUTO_TEST_CASE(write)
{
  HdfFile h("hdf_file_write.h5", HdfFile::CREATE);
  add_file_to_cleanup("hdf_file_write.h5");
  Array<double, 2> d(2, 3);
  d = 1, 2, 3, 4, 5, 6;
  Array<int, 3> d2(2, 3, 4);
  d2 = 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20,
  21, 22, 23, 24;

  Array<std::string, 2> st_var(2, 3);
  st_var = "s1", "s2", "s3", "t1", "t2", "t3";

  // Gather c pointers from strings above
  Array<const char*, 2> st_fixed(st_var.shape());
  for(int i = 0; i < st_fixed.rows(); i++) {
    for(int j = 0; j < st_fixed.cols(); j++) {
      st_fixed(i, j) = st_var(i, j).c_str();
    }
  }

  h.write_field("/TestGroup/TestSubGroup/Test", d);
  h.write_field("/TestGroup/TestSubGroup2/Test2", d2);
  h.write_field("/TestGroup/TestSubGroup2/TestVarString", st_var);
  h.write_field("/TestGroup/TestSubGroup2/TestFixedString", st_fixed);
  h.write_field("/TestGroup/TestSubGroup2/Scalar", 5.2);
  h.write_attribute("/TestGroup/TestSubGroup/Test/att1", 4);
  h.write_attribute("/TestGroup/TestSubGroup/att2", d);
  h.write_attribute("/TestGroup2/TestSubGroup3/att3", 4);
  h.write_attribute("/TestGroup4/TestSubGroup/att4", "hi there");
  h.dimension_metadata("Dim1", "This is a description", 2);
  h.dimension_metadata("Dim2", "This is a description", 3);
  h.shape_metadata("Arr1", "Dim1");
  h.shape_metadata("Arr2", "Dim1", "Dim2");
  std::vector<std::string> svec;
  svec.emplace_back("string1");
  svec.emplace_back("string2");
  h.write_attribute("/TestGroup4/att5", svec);
  h.close();
  HdfFile hread("hdf_file_write.h5");
  Array<double, 2> dread =
      hread.read_field<double, 2>("/TestGroup/TestSubGroup/Test");
  Array<int, 3> d2read =
      hread.read_field<int, 3>("/TestGroup/TestSubGroup2/Test2");
  Array<std::string, 2> stread_var = hread.read_field<std::string, 2>(
      "/TestGroup/TestSubGroup2/TestVarString");
  Array<std::string, 2> stread_fix = hread.read_field<std::string, 2>(
      "/TestGroup/TestSubGroup2/TestFixedString");
  double sread = hread.read_field<double>("/TestGroup/TestSubGroup2/Scalar");
  int att1read = hread.read_attribute<int>("/TestGroup/TestSubGroup/Test/att1");
  Array<double, 2> att2read =
      hread.read_attribute<double, 2>("/TestGroup/TestSubGroup/att2");
  BOOST_CHECK_MATRIX_CLOSE(dread, d);
  BOOST_CHECK_MATRIX_CLOSE(d2read, d2);
  BOOST_CHECK_EQUAL(stread_var(0, 0), "s1");
  BOOST_CHECK_EQUAL(stread_var(0, 1), "s2");
  BOOST_CHECK_EQUAL(stread_var(0, 2), "s3");
  BOOST_CHECK_EQUAL(stread_var(1, 0), "t1");
  BOOST_CHECK_EQUAL(stread_var(1, 1), "t2");
  BOOST_CHECK_EQUAL(stread_var(1, 2), "t3");
  BOOST_CHECK_EQUAL(stread_fix(0, 0), "s1");
  BOOST_CHECK_EQUAL(stread_fix(0, 1), "s2");
  BOOST_CHECK_EQUAL(stread_fix(0, 2), "s3");
  BOOST_CHECK_EQUAL(stread_fix(1, 0), "t1");
  BOOST_CHECK_EQUAL(stread_fix(1, 1), "t2");
  BOOST_CHECK_EQUAL(stread_fix(1, 2), "t3");
  BOOST_CHECK_CLOSE(sread, 5.2, 1e-5);
  BOOST_CHECK_EQUAL(att1read, 4);
  BOOST_CHECK_MATRIX_CLOSE(att2read, d);
  BOOST_CHECK_EQUAL(hread.read_attribute<int>("/TestGroup2/TestSubGroup3/att3"),
                    4);
  BOOST_CHECK_EQUAL(
      hread.read_attribute<std::string>("/TestGroup4/TestSubGroup/att4"),
      "hi there");
  std::vector<std::string> att5read =
      hread.read_attribute<std::vector<std::string>>("/TestGroup4/att5");
  BOOST_CHECK_EQUAL(static_cast<int>(att5read.size()), 2);
  BOOST_CHECK_EQUAL(att5read[0], "string1");
  BOOST_CHECK_EQUAL(att5read[1], "string2");
}

BOOST_AUTO_TEST_CASE(bad_data)
{
  BOOST_CHECK_THROW(HdfFile h(test_data_dir() + "bad_file"),
                    FullPhysics::Exception);
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(write_scalars_and_int64)
{
  {
    HdfFile h("hdf_file_write2.h5", HdfFile::CREATE);
    add_file_to_cleanup("hdf_file_write2.h5");
    BOOST_CHECK_EQUAL(h.mode(), HdfFile::CREATE);
    h.write_field("/G/Str", std::string("a std string"));
    h.write_field("/G/CStr", "a c string");
    Array<int64_t, 1> l(3);
    l = 10000000000LL, 2, 3;
    h.write_field("/G/Long", l);
    h.write_field("/G/LongScalar", static_cast<int64_t>(7));
    h.close();
  }
  HdfFile hread("hdf_file_write2.h5");
  BOOST_CHECK_EQUAL(hread.mode(), HdfFile::READ);
  Array<int64_t, 1> lr = hread.read_field<int64_t, 1>("/G/Long");
  BOOST_CHECK_EQUAL(lr(0), 10000000000LL);
  BOOST_CHECK_EQUAL(lr(2), 3);
  BOOST_CHECK_EQUAL(hread.read_field<int64_t>("/G/LongScalar"), 7);
  BOOST_CHECK_EQUAL(hread.read_field<std::string>("/G/Str"), "a std string");
  BOOST_CHECK_EQUAL(hread.read_field<std::string>("/G/CStr"), "a c string");
}

// Origin: plan FT9 step 4f, bug list row 148
BOOST_AUTO_TEST_CASE(root_attribute)
{
  // An attribute of the root group is written as it is read
  {
    HdfFile h("hdf_file_write3.h5", HdfFile::CREATE);
    add_file_to_cleanup("hdf_file_write3.h5");
    h.write_attribute("/RootAtt", 5);
    h.close();
  }
  HdfFile hread("hdf_file_write3.h5");
  BOOST_CHECK(hread.has_attribute("/RootAtt"));
  BOOST_CHECK_EQUAL(hread.read_attribute<int>("/RootAtt"), 5);
}

// Origin: plan FT9 step 4f, bug list row 92
BOOST_AUTO_TEST_CASE(empty_name)
{
  // An empty name (or one that expands to nothing) is reported as a
  // file that can't be opened
  CHECK_THROW_EXCEPTION_CONTAINS(HdfFile h(""), "While trying to open file ''");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(rank_and_name_checks)
{
  {
    HdfFile h("hdf_file_rank.h5", HdfFile::CREATE);
    add_file_to_cleanup("hdf_file_rank.h5");
    Array<double, 1> d1(3);
    d1 = 1.0, 2.0, 3.0;
    h.write_field("/D1", d1);
    Array<std::string, 1> s1(2);
    s1 = "a", "b";
    h.write_field("/S1", s1);
    h.write_attribute("/D1/Att", 5.0);
    Array<double, 2> a2(2, 2);
    a2 = 1.0, 2.0, 3.0, 4.0;
    h.write_attribute("/D1/Att2", a2);
    h.close();
  }
  HdfFile r("hdf_file_rank.h5");
  // A dataset read with the wrong number of dimensions, in each of the
  // ways to read one
  CHECK_THROW_EXCEPTION_CONTAINS(
      r.read_shape<2>("/D1"),
      "Dataset /D1 does not have the expected rank of 2");
  CHECK_THROW_EXCEPTION_CONTAINS(
      (r.read_field<double, 2>("/D1")),
      "Dataset /D1 does not have the expected rank of 2");
  CHECK_THROW_EXCEPTION_CONTAINS(
      (r.read_field<double, 2>("/D1", TinyVector<int, 2>(0, 0),
                               TinyVector<int, 2>(1, 1))),
      "Dataset /D1 does not have the expected rank of 2");
  CHECK_THROW_EXCEPTION_CONTAINS(
      (r.read_field<std::string, 2>("/S1")),
      "Dataset /S1 does not have the expected rank of 2");
  CHECK_THROW_EXCEPTION_CONTAINS(
      (r.read_field<std::string, 2>("/S1", TinyVector<int, 2>(0, 0),
                                    TinyVector<int, 2>(1, 1))),
      "Dataset /S1 does not have the expected rank of 2");
  // And an attribute, which is also one with a name that has a group
  CHECK_THROW_EXCEPTION_CONTAINS(
      (r.read_attribute<double, 2>("/D1/Att")),
      "Attribute /D1/Att does not have the expected rank of 2");
  CHECK_THROW_EXCEPTION_CONTAINS(
      r.read_attribute<std::vector<std::string>>("/D1/Att2"),
      "Attribute /D1/Att2 does not have the expected rank of 1");
  CHECK_THROW_EXCEPTION_CONTAINS(
      (r.read_attribute<double, 1>("NoGroup")),
      "The attribute name 'NoGroup' is not a valid name");
  HdfFile w("hdf_file_rank2.h5", HdfFile::CREATE);
  add_file_to_cleanup("hdf_file_rank2.h5");
  CHECK_THROW_EXCEPTION_CONTAINS(
      w.write_attribute("NoGroup", 1.0),
      "The attribute name 'NoGroup' is not a valid name");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(old_unit_names)
{
  // The older "Unit" attribute of OCO data has a few names
  {
    HdfFile h("hdf_file_units.h5", HdfFile::CREATE);
    add_file_to_cleanup("hdf_file_units.h5");
    h.write_field("/Dist", 1.0);
    h.write_attribute("/Dist/Unit", std::string("Distance_m"));
    h.write_field("/Odd", 1.0);
    h.write_attribute("/Odd/Unit", std::string("Furlongs"));
    h.close();
  }
  HdfFile r("hdf_file_units.h5");
  BOOST_CHECK(r.read_units("/Dist") == units::m);
  CHECK_THROW_EXCEPTION_CONTAINS(
      r.read_units("/Odd"),
      "Unrecognized unit 'Furlongs' found for attribute /Odd/Unit");
}

// Origin: F0's sanitizer run (2026-12-10), bug list row 213. Each read of
// variable length strings (a dataset of any rank, whole or a hyperslab, and
// a vector attribute) leaked HDF5's copy of every string. LeakSanitizer
// reported it only when later test cases had run (it is conservative, and
// stale copies of the pointers kept the strings "reachable"), so the heap
// is measured too: a leak grows it by about 15 MB here.
BOOST_AUTO_TEST_CASE(variable_length_strings_freed)
{
  const int n = 100;
  Array<std::string, 1> s1(n);
  Array<std::string, 2> s2(10, 10);
  std::vector<std::string> sv(n);
  for(int i = 0; i < n; ++i) {
    s1(i) =
        std::string(200, static_cast<char>('a' + i % 26)) + std::to_string(i);
    s2(i / 10, i % 10) = "s2 " + s1(i);
    sv[static_cast<std::size_t>(i)] = "att " + s1(i);
  }
  {
    HdfFile h("hdf_file_vlen.h5", HdfFile::CREATE);
    add_file_to_cleanup("hdf_file_vlen.h5");
    h.write_field("/S1", s1);
    h.write_field("/S2", s2);
    h.write_attribute("/S1/Att", sv);
    h.close();
  }
  HdfFile r("hdf_file_vlen.h5");
  TinyVector<int, 1> start(10), size(50);
  auto read_all = [&](bool Check) {
    Array<std::string, 1> r1 = r.read_field<std::string, 1>("/S1");
    Array<std::string, 2> r2 = r.read_field<std::string, 2>("/S2");
    Array<std::string, 1> rh = r.read_field<std::string, 1>("/S1", start, size);
    std::vector<std::string> rv =
        r.read_attribute<std::vector<std::string>>("/S1/Att");
    if(Check) {
      BOOST_CHECK(all(r1 == s1));
      BOOST_CHECK(all(r2 == s2));
      BOOST_CHECK(all(rh == s1(Range(10, 59))));
      BOOST_CHECK(rv == sv);
    }
  };
  // The first read fills HDF5's caches
  read_all(true);
  long before = heap_in_use();
  for(int i = 0; i < 200; ++i)
    read_all(false);
  long after = heap_in_use();
  if(before >= 0)
    BOOST_CHECK_LT(after - before, 1000000L);
}

// Origin: F0's sanitizer run (2026-12-10), bug list row 213. A variable
// length string never written reads from HDF5 as a null pointer, which
// is an empty string (std::string of a null pointer is undefined).
BOOST_AUTO_TEST_CASE(variable_length_string_never_written)
{
  {
    H5::H5File f("hdf_file_vlen_empty.h5", H5F_ACC_TRUNC);
    add_file_to_cleanup("hdf_file_vlen_empty.h5");
    hsize_t dim[1] = {2};
    H5::DataSpace ds(1, dim);
    H5::StrType st(H5::PredType::C_S1, H5T_VARIABLE);
    f.createDataSet("/S", st, ds);
  }
  HdfFile r("hdf_file_vlen_empty.h5");
  Array<std::string, 1> v = r.read_field<std::string, 1>("/S");
  BOOST_CHECK_EQUAL(v.rows(), 2);
  BOOST_CHECK_EQUAL(v(0), "");
  BOOST_CHECK_EQUAL(v(1), "");
}

// Origin: F0's sanitizer run (2026-12-10), bug list row 214.
// read_attribute<std::vector<std::string> > read a fixed length string
// attribute into an array of char*, so the characters were taken as
// pointers (and a string longer than a pointer wrote past the array).
// Each string ends at its first NUL and loses its trailing spaces, as the
// other string reads do.
BOOST_AUTO_TEST_CASE(fixed_length_string_vector_attribute)
{
  {
    H5::H5File f("hdf_file_fixed_att.h5", H5F_ACC_TRUNC);
    add_file_to_cleanup("hdf_file_fixed_att.h5");
    hsize_t dim[1] = {3};
    H5::DataSpace ds(1, dim);
    H5::StrType st(H5::PredType::C_S1, 16);
    H5::Attribute a = f.openGroup("/").createAttribute("Att", st, ds);
    char data[3][16];
    memset(data, 0, sizeof(data));
    strcpy(data[0], "first string");
    strcpy(data[1], "second");
    memcpy(data[2], "space padded    ", 16);
    a.write(st, data);
  }
  HdfFile r("hdf_file_fixed_att.h5");
  std::vector<std::string> v =
      r.read_attribute<std::vector<std::string>>("/Att");
  BOOST_CHECK_EQUAL(static_cast<int>(v.size()), 3);
  if(v.size() == 3) {
    BOOST_CHECK_EQUAL(v[0], "first string");
    BOOST_CHECK_EQUAL(v[1], "second");
    BOOST_CHECK_EQUAL(v[2], "space padded");
  }
}

// Origin: F0's sanitizer run (2026-12-10), bug list row 212. A mode that
// isn't one of the enum's (an int from Python) is an error; it was
// undefined behavior before the enum had a fixed underlying type.
BOOST_AUTO_TEST_CASE(unknown_mode)
{
  CHECK_THROW_EXCEPTION_CONTAINS(
      HdfFile h("hdf_file_mode.h5", static_cast<HdfFile::Mode>(99)),
      "Unknown HdfFile mode 99");
}

// Origin: review pass 1, S1 (bug 241)
BOOST_AUTO_TEST_CASE(loading_a_created_file_keeps_it)
{
  const std::string fname = "hdf_file_created_load.h5";
  add_file_to_cleanup(fname);
  std::string archive;
  {
    auto h = boost::make_shared<HdfFile>(fname, HdfFile::CREATE);
    Array<double, 1> d(3);
    d = 1, 2, 3;
    h->write_field("x", d);
    archive = serialize_write_string(h);
  }
  // Loading used to create the file again, which emptied it
  for(int i = 0; i < 2; ++i) {
    auto h = serialize_read_string<HdfFile>(archive);
    BOOST_REQUIRE(h->has_object("x"));
    Array<double, 1> expect(3);
    expect = 1, 2, 3;
    const Array<double, 1> x(h->read_field<double, 1>("x"));
    BOOST_CHECK_MATRIX_CLOSE(x, expect);
    BOOST_CHECK_EQUAL(h->mode(), HdfFile::READ);
  }
}

// Origin: review pass 1, S1 (bug 241)
BOOST_AUTO_TEST_CASE(loading_a_read_write_file)
{
  const std::string fname = "hdf_file_rw_load.h5";
  add_file_to_cleanup(fname);
  {
    HdfFile h(fname, HdfFile::CREATE);
  }
  std::string archive;
  {
    auto h = boost::make_shared<HdfFile>(fname, HdfFile::READ_WRITE);
    archive = serialize_write_string(h);
  }
  auto h = serialize_read_string<HdfFile>(archive);
  BOOST_CHECK_EQUAL(h->mode(), HdfFile::READ_WRITE);
}

// Origin: review pass 1, S2 (and I13.3 through OutputHdf)
BOOST_AUTO_TEST_CASE(file_name_with_blank)
{
  // The part before the blank was taken as the name, and emptied
  add_file_to_cleanup("hdf_file_blank");
  add_file_to_cleanup("hdf_file_blank (1).h5");
  {
    HdfFile h("hdf_file_blank", HdfFile::CREATE);
    h.write_field("/first", 1.5);
  }
  {
    HdfFile h("hdf_file_blank (1).h5", HdfFile::CREATE);
    h.write_field("/second", 2.5);
  }
  BOOST_CHECK(std::filesystem::exists("hdf_file_blank (1).h5"));
  BOOST_CHECK_EQUAL(HdfFile("hdf_file_blank").read_field<double>("/first"),
                    1.5);
  BOOST_CHECK_EQUAL(
      HdfFile("hdf_file_blank (1).h5").read_field<double>("/second"), 2.5);
}

// Origin: review pass 1, S2. is_hdf took the name unexpanded.
BOOST_AUTO_TEST_CASE(file_name_with_variable)
{
  add_file_to_cleanup("hdf_file_variable.h5");
  setenv("REFRACTOR_HDF_FILE_TEST", "hdf_file_variable", 1);
  {
    HdfFile h("${REFRACTOR_HDF_FILE_TEST}.h5", HdfFile::CREATE);
    h.write_field("/x", 1.5);
  }
  BOOST_CHECK(std::filesystem::exists("hdf_file_variable.h5"));
  BOOST_CHECK(HdfFile::is_hdf("$REFRACTOR_HDF_FILE_TEST.h5"));
  unsetenv("REFRACTOR_HDF_FILE_TEST");
  CHECK_THROW_EXCEPTION_CONTAINS(HdfFile("${REFRACTOR_HDF_FILE_TEST}.h5"),
                                 "'REFRACTOR_HDF_FILE_TEST' is not set");
  CHECK_THROW_EXCEPTION_CONTAINS(
      HdfFile::is_hdf("${REFRACTOR_HDF_FILE_TEST}.h5"),
      "'REFRACTOR_HDF_FILE_TEST' is not set");
}

// Origin: review pass 1, S3. All of the dataset was read into the one
// value, over what is behind it in memory.
BOOST_AUTO_TEST_CASE(read_scalar_checks_size)
{
  add_file_to_cleanup("hdf_file_scalar.h5");
  {
    HdfFile h("hdf_file_scalar.h5", HdfFile::CREATE);
    Array<double, 1> d0(0), d1(1), d2(2);
    d1 = 1.5;
    d2 = 1.5, 2.5;
    Array<double, 2> d11(1, 1);
    d11 = 3.5;
    Array<int, 1> i2(2);
    i2 = 1, 2;
    Array<std::string, 1> s2(2);
    s2 = std::string("a"), std::string("b");
    h.write_field("/scalar", 0.5);
    h.write_field("/d0", d0);
    h.write_field("/d1", d1);
    h.write_field("/d2", d2);
    h.write_field("/d11", d11);
    h.write_field("/i2", i2);
    h.write_field("/s2", s2);
    h.write_field("/s1", std::string("abc"));
  }
  HdfFile h("hdf_file_scalar.h5");
  BOOST_CHECK_EQUAL(h.read_field<double>("/scalar"), 0.5);
  BOOST_CHECK_EQUAL(h.read_field<double>("/d1"), 1.5);
  BOOST_CHECK_EQUAL(h.read_field<double>("/d11"), 3.5);
  BOOST_CHECK_EQUAL(h.read_field<std::string>("/s1"), "abc");
  CHECK_THROW_EXCEPTION_CONTAINS(h.read_field<double>("/d0"),
                                 "The field /d0 in the file "
                                 "'hdf_file_scalar.h5' has 0 elements");
  CHECK_THROW_EXCEPTION_CONTAINS(h.read_field<double>("/d2"),
                                 "has 2 elements, a scalar was expected");
  CHECK_THROW_EXCEPTION_CONTAINS(h.read_field<int>("/i2"), "has 2 elements");
  CHECK_THROW_EXCEPTION_CONTAINS(h.read_field<std::string>("/s2"),
                                 "has 2 elements");
}

// Origin: review pass 1, S28. A file with the netCDF attribute "units" was
// given the default units.
BOOST_AUTO_TEST_CASE(default_units)
{
  add_file_to_cleanup("hdf_file_units.h5");
  {
    HdfFile h("hdf_file_units.h5", HdfFile::CREATE);
    Array<double, 1> d(2);
    d = 1, 2;
    for(const char* n : {"/none", "/lower", "/upper", "/old"})
      h.write_field(n, d);
    h.write_attribute("/lower/units", std::string("m"));
    h.write_attribute("/upper/Units", std::string("m"));
    h.write_attribute("/old/Unit", std::string("Distance_m"));
  }
  HdfFile h("hdf_file_units.h5");
  TinyVector<int, 1> start(1), size(1);
  for(const char* n : {"/lower", "/upper", "/old"}) {
    BOOST_CHECK_EQUAL((h.read_field_with_unit<double, 1>(n, units::km).units),
                      units::m);
    BOOST_CHECK_EQUAL(
        (h.read_field_with_unit<double, 1>(n, units::km, start, size).units),
        units::m);
  }
  BOOST_CHECK_EQUAL(
      (h.read_field_with_unit<double, 1>("/none", units::km).units), units::km);
  ArrayWithUnit<double, 1> v =
      h.read_field_with_unit<double, 1>("/none", units::km, start, size);
  BOOST_CHECK_EQUAL(v.units, units::km);
  BOOST_CHECK_EQUAL(v.value(0), 2);
}

BOOST_AUTO_TEST_SUITE_END()
