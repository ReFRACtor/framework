#include "unit_test_support.h"
#include "pca_fixture.h"
// Origin: F0 step 9, bug 183 (a sibling): a second inclusion checks the
// include guard
#include "pca_fixture.h"

#include "hdf_file.h"

#include "pca_binning.h"

#include "optical_properties_wrt_rt.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(pca_binning, PcaFixture)

BOOST_AUTO_TEST_CASE(compare_with_offline)
{
  boost::shared_ptr<HdfFile> expt_data(
      new HdfFile(test_data_dir() + "in/pca/binning_test_data.h5"));

  // Matches
  auto num_bin_points_shape = expt_data->read_shape<1>("num_bin_points");
  int num_bins = num_bin_points_shape(0);
  int primary_abs_index = 0;
  auto binning = PCABinning(opt_props, PCABinning::Method::UVVSWIR_V4, num_bins,
                            primary_abs_index);

  // Get expected values
  auto num_bin_points_expt = expt_data->read_field<int, 1>("num_bin_points");
  auto bin_indexes_expt_packed =
      expt_data->read_field<int, 1>("bin_indexes_packed");

  // Compare number of bin points, if this isn't the same the following certainly won't work
  std::cerr << "expt = " << num_bin_points_expt << '\n';
  std::cerr << "calc = " << binning.num_bin_points() << '\n';
  BOOST_CHECK_MATRIX_CLOSE(num_bin_points_expt, binning.num_bin_points());

  // Compare bin indexes while unpacking the saved values
  int pack_start = 0;
  for(int bidx = 0; bidx < num_bins; bidx++) {
    int npoints = num_bin_points_expt(bidx);

    // Remove 1 from expected values to make them zero based indexes
    BOOST_CHECK_MATRIX_CLOSE(
        bin_indexes_expt_packed(Range(pack_start, pack_start + npoints - 1)) -
            1,
        binning.bin_indexes()[static_cast<std::size_t>(bidx)]);
    pack_start += npoints;
  }
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(argument_checks)
{
  std::vector<boost::shared_ptr<OpticalProperties>> none;
  CHECK_THROW_EXCEPTION_CONTAINS(
      PCABinning(none, PCABinning::Method::UVVSWIR_V4, 11, 0),
      "No optical property information present for PCA binning");
  // Each method has its number of bins
  CHECK_THROW_EXCEPTION_CONTAINS(
      PCABinning(opt_props, PCABinning::Method::UVVSWIR_V4, 9, 0),
      "UVVSWIR PCA binning V4 method must use 11 bins");
  CHECK_THROW_EXCEPTION_CONTAINS(
      PCABinning(opt_props, PCABinning::Method::UVVSWIR_V3, 11, 0),
      "UVVSWIR PCA binning V3 method must use 9 bins");
  CHECK_THROW_EXCEPTION_CONTAINS(
      PCABinning(opt_props, static_cast<PCABinning::Method>(99), 11, 0),
      "Unknown PCA binning method: 99");
}

// The V5 method makes as many bins as the data needs. More than were asked
// for used to be written past the end of the arrays.
// Origin: review pass 1, R9
BOOST_AUTO_TEST_CASE(too_many_bins_v5)
{
  CHECK_THROW_EXCEPTION_CONTAINS(
      PCABinning(opt_props, PCABinning::Method::UVVSWIR_V5, 1, 0),
      "UVVSWIR PCA binning V5 method: the data needs more than the 1 bins "
      "asked for");
}

// The V3 method merges a bin of fewer than 30 points at the top into the one
// below, so it returns fewer bins than the 9 asked for. The check of the
// result looked at all 9, and with fewer than 30 points in all the merging went
// on below the first bin.
// Origin: review pass 1, found by R3's PCA thermal test (bug 317)
BOOST_AUTO_TEST_CASE(merged_bins_v3)
{
  for(std::size_t npoint :
      {opt_props.size(), std::size_t(40), std::size_t(5)}) {
    BOOST_REQUIRE_LE(npoint, opt_props.size());
    std::vector<boost::shared_ptr<OpticalProperties>> props(
        opt_props.begin(),
        opt_props.begin() + static_cast<std::ptrdiff_t>(npoint));
    PCABinning binning(props, PCABinning::Method::UVVSWIR_V3, 9, 0);
    auto bins = binning.bin_indexes();
    BOOST_CHECK_GE(bins.size(), 1u);
    BOOST_CHECK_LE(bins.size(), 9u);
    BOOST_REQUIRE_EQUAL(binning.num_bin_points().rows(),
                        static_cast<int>(bins.size()));
    // Each point is in one bin, and the top bin isn't small unless it is the
    // only one
    std::vector<int> count(npoint, 0);
    for(std::size_t i = 0; i < bins.size(); i++) {
      BOOST_CHECK_EQUAL(bins[i].rows(),
                        binning.num_bin_points()(static_cast<int>(i)));
      for(int j = 0; j < bins[i].rows(); j++)
        count.at(static_cast<std::size_t>(bins[i](j)))++;
    }
    for(int c : count)
      BOOST_CHECK_EQUAL(c, 1);
    if(bins.size() > 1)
      BOOST_CHECK_GE(bins.back().rows(), 30);
  }
}

BOOST_AUTO_TEST_SUITE_END()
