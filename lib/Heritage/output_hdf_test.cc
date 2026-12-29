#include "unit_test_support.h"
#include "output_hdf.h"
#include <cerrno>

using namespace FullPhysics;
using namespace blitz;

class CalcData {
public:
  explicit CalcData(int D) : d(D) {}
  int d_val() const { return d; }
  int d_val_fake_error() const { throw Exception("fake error"); }
private:
  int d;
};

BOOST_FIXTURE_TEST_SUITE(output_hdf, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  boost::shared_ptr<HdfFileGenerating> hf(
      new HdfFileGenerating("output_hdf.h5"));
  add_file_to_cleanup("output_hdf.h5");
  OutputHdf h(hf, 20, 112, 5, 3);
  boost::shared_ptr<CalcData> c1(new CalcData(1));
  boost::shared_ptr<CalcData> c2(new CalcData(2));
  h.register_data_source("/Test/C1", &CalcData::d_val, c1);
  h.register_data_source("/Test/C2", &CalcData::d_val, c2);
  // Try each of the hardcoded shapes
  Array<int, 1> iarr;
  Array<double, 1> darr;
  iarr.resize(20);
  darr.resize(20);
  iarr = 1;
  darr = 2.0;
  h.register_data_source("/Test/ilev", iarr);
  h.register_data_source("/Test/dlev", darr);
  iarr.resize(112);
  darr.resize(112);
  iarr = 1;
  darr = 2.0;
  h.register_data_source("/Test/istate", iarr);
  h.register_data_source("/Test/dstate", darr);
  iarr.resize(5);
  darr.resize(5);
  iarr = 1;
  darr = 2.0;
  h.register_data_source("/Test/iaer", iarr);
  h.register_data_source("/Test/daer", darr);
  // And one unrecognized size
  iarr.resize(12);
  darr.resize(12);
  iarr = 1;
  darr = 2.0;
  h.register_data_source("/Test/iunr", iarr);
  h.register_data_source("/Test/dunr", darr);

  // Same for 2d arrays.
  Array<int, 2> iarr2(112, 112);
  Array<double, 2> darr2(112, 112);
  iarr2 = 1;
  darr2 = 2.0;
  h.register_data_source("/Test/istatestate", iarr2);
  h.register_data_source("/Test/dstatestate", darr2);
  iarr2.resize(10, 10);
  darr2.resize(10, 10);
  iarr2 = 1;
  darr2 = 2.0;
  h.register_data_source("/Test/iunkunk", iarr2);
  h.register_data_source("/Test/dunkunk", darr2);
  h.write();
  hf->close();
  HdfFile hread("output_hdf.h5");
  BOOST_CHECK_EQUAL(hread.read_field<int>("/Test/C1"), 1);
  BOOST_CHECK_EQUAL(hread.read_field<int>("/Test/C2"), 2);
  BOOST_CHECK_EQUAL(hread.read_attribute<std::string>("/Test/C1/Shape"),
                    "Retrieval_Array");
  BOOST_CHECK_EQUAL(hread.read_attribute<std::string>("/Test/daer/Shape"),
                    "Retrieval_Aerosol_Array");
  BOOST_CHECK_EQUAL(hread.read_attribute<std::string>("/Test/iaer/Shape"),
                    "Retrieval_Aerosol_Array");
  BOOST_CHECK_EQUAL(hread.read_attribute<std::string>("/Test/dlev/Shape"),
                    "Retrieval_Level_Array");
  BOOST_CHECK_EQUAL(hread.read_attribute<std::string>("/Test/ilev/Shape"),
                    "Retrieval_Level_Array");
  BOOST_CHECK_EQUAL(hread.read_attribute<std::string>("/Test/dstate/Shape"),
                    "Retrieval_StateVectorElement_Array");
  BOOST_CHECK_EQUAL(hread.read_attribute<std::string>("/Test/istate/Shape"),
                    "Retrieval_StateVectorElement_Array");
  BOOST_CHECK_EQUAL(
      hread.read_attribute<std::string>("/Test/dstatestate/Shape"),
      "Retrieval_StateVectorElement_StateVectorElement_Array");
  BOOST_CHECK_EQUAL(
      hread.read_attribute<std::string>("/Test/istatestate/Shape"),
      "Retrieval_StateVectorElement_StateVectorElement_Array");
}

BOOST_AUTO_TEST_CASE(test_error)
{
  boost::shared_ptr<HdfFileGenerating> hf1(
      new HdfFileGenerating("output_hdf.h5"));
  boost::shared_ptr<HdfFileGenerating> hf2(
      new HdfFileGenerating("output_hdf.h5.error"));
  OutputHdf h(hf1, 20, 112, 5, 3);
  OutputHdf herr(hf2, 20, 112, 5, 3);
  add_file_to_cleanup("output_hdf.h5");
  add_file_to_cleanup("output_hdf.h5.error");
  boost::shared_ptr<CalcData> c1(new CalcData(1));
  boost::shared_ptr<CalcData> c2(new CalcData(2));
  h.register_data_source("/Test/C1", &CalcData::d_val_fake_error, c1);
  h.register_data_source("/Test/C2", &CalcData::d_val, c2);
  herr.register_data_source("/Test/C1", &CalcData::d_val_fake_error, c1);
  herr.register_data_source("/Test/C2", &CalcData::d_val, c2);
  BOOST_CHECK_THROW(h.write(), Exception);
  herr.write_best_attempt();
  hf1->close();
  hf2->close();
  // Normal file should not exist
  BOOST_CHECK(fopen("output_hdf.h5", "r") == nullptr);
  BOOST_CHECK_EQUAL(errno, ENOENT);
  // Error file should have C2, but not C1
  HdfFile hread("output_hdf.h5.error");
  BOOST_CHECK_EQUAL(hread.read_field<int>("/Test/C2"), 2);
  BOOST_CHECK_THROW(hread.read_field<int>("/Test/C1"), Exception);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(file_name_constructor_and_rank_3)
{
  {
    OutputHdf h("output_hdf_fname.h5", 20, 112, 5, 3);
    add_file_to_cleanup("output_hdf_fname.h5");
    BOOST_CHECK_EQUAL(h.print_to_string(), "OutputHdf");
    Array<double, 3> d3(2, 3, 4);
    d3 = 1.5;
    Array<std::string, 3> s3(2, 1, 2);
    s3 = "a";
    h.register_data_source("/Test/d3", d3);
    h.register_data_source("/Test/s3", s3);
    h.write();
  }
  // The rank 3 arrays get the extra leading dimension, and no Shape
  HdfFile hread("output_hdf_fname.h5");
  Array<double, 4> d4(hread.read_field<double, 4>("/Test/d3"));
  BOOST_CHECK_EQUAL(d4.extent(firstDim), 1);
  BOOST_CHECK_EQUAL(d4.extent(thirdDim), 3);
  BOOST_CHECK_CLOSE(d4(0, 1, 2, 3), 1.5, 1e-10);
  BOOST_CHECK(!hread.has_attribute("/Test/d3/Shape"));
  Array<std::string, 4> s4(hread.read_field<std::string, 4>("/Test/s3"));
  BOOST_CHECK_EQUAL(s4(0, 1, 0, 1), "a");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(dimension_checks)
{
  boost::shared_ptr<HdfFileGenerating> hf(
      new HdfFileGenerating("output_hdf_dims.h5"));
  add_file_to_cleanup("output_hdf_dims.h5");
  // The sizes of the level, state vector and aerosol dimensions have to
  // differ, they tell the shape of the data
  CHECK_THROW_EXCEPTION_CONTAINS(
      OutputHdf(hf, 20, 20, 5, 3),
      "The values of Num_level = 20, Statevector_size = 20,\nand Num_aerosol = "
      "5 violates this assumption.");
  CHECK_THROW_EXCEPTION_CONTAINS(OutputHdf(hf, 20, 5, 5, 3),
                                 "Num_aerosol = 5 violates this assumption.");
  CHECK_THROW_EXCEPTION_CONTAINS(OutputHdf(hf, 5, 112, 5, 3),
                                 "Num_aerosol = 5 violates this assumption.");
}

// A second write failed on the fields that were there, and the clean up
// after that error deleted the file of the first.
// Origin: review pass 1, I13
BOOST_AUTO_TEST_CASE(second_write)
{
  {
    OutputHdf h("output_hdf_twice.h5", 20, 112, 5, 3);
    add_file_to_cleanup("output_hdf_twice.h5");
    h.register_data_source("/Test/C1", 7);
    h.write();
    CHECK_THROW_EXCEPTION_CONTAINS(h.write(), "the file is written already");
    h.write_best_attempt();
  }
  HdfFile hread("output_hdf_twice.h5");
  BOOST_CHECK_EQUAL(hread.read_field<int>("/Test/C1"), 7);
}

// An atmosphere without aerosols was refused
// Origin: review pass 1, I13
BOOST_AUTO_TEST_CASE(no_aerosol)
{
  {
    OutputHdf h("output_hdf_no_aerosol.h5", 20, 112, 0, 3);
    add_file_to_cleanup("output_hdf_no_aerosol.h5");
    h.register_data_source("/Test/C1", 7);
    h.write();
  }
  HdfFile hread("output_hdf_no_aerosol.h5");
  BOOST_CHECK_EQUAL(hread.read_field<int>("/Test/C1"), 7);
}

BOOST_AUTO_TEST_SUITE_END()
