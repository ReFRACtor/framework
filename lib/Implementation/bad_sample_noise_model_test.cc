#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "bad_sample_noise_model.h"
#include "example_level_1b.h"
#include "fp_exception.h"
#include <iostream>

using namespace FullPhysics;
using namespace blitz;

class PassThroughNoiseModel : public NoiseModel {
public:
  PassThroughNoiseModel(const blitz::Array<double, 1> uncert_in)
    : uncert(uncert_in)
  {
  }
  blitz::Array<double, 1> uncertainty(
      [[maybe_unused]] int Spec_index,
      [[maybe_unused]] const blitz::Array<double, 1>& Radiance) const override
  {
    return uncert;
  }
private:
  blitz::Array<double, 1> uncert;
};

BOOST_FIXTURE_TEST_SUITE(bad_sample_noise_model, GlobalFixture)
BOOST_AUTO_TEST_CASE(basic)
{
  boost::shared_ptr<HdfFile> h(
      new HdfFile(test_data_dir() + "in/common/l1b_example_data.h5"));
  ExampleLevel1b l1b = ExampleLevel1b(h, "2014090915251774");
  Array<double, 1> uncertainty_calc = l1b.radiance(0).uncertainty();
  Array<bool, 2> bad_sample(3, uncertainty_calc.rows());
  bad_sample = false;
  bad_sample(0, 10) = true;
  boost::shared_ptr<NoiseModel> noise_model(
      new PassThroughNoiseModel(uncertainty_calc));
  BadSampleNoiseModel bnm(noise_model, bad_sample, 1e20);
  uncertainty_calc(10) = 1e20;
  BOOST_CHECK_MATRIX_CLOSE_TOL(bnm.uncertainty(0, l1b.radiance(0).data()),
                               uncertainty_calc, 1e-3);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(accessors_and_print)
{
  Array<double, 1> uncert(5);
  uncert = 1, 2, 3, 4, 5;
  Array<bool, 2> bad_sample(2, 5);
  bad_sample = false;
  bad_sample(1, 3) = true;
  boost::shared_ptr<NoiseModel> noise_model(new PassThroughNoiseModel(uncert));
  BadSampleNoiseModel bnm(noise_model, bad_sample, 1e20);
  BOOST_CHECK_CLOSE(bnm.bad_sample_uncertainty(), 1e20, 1e-10);
  BOOST_CHECK(bnm.underlying_noise_model() == noise_model);
  BOOST_CHECK_EQUAL(bnm.bad_sample_mask().rows(), 2);
  BOOST_CHECK_EQUAL(bnm.bad_sample_mask().cols(), 5);
  BOOST_CHECK(bnm.bad_sample_mask()(1, 3));
  BOOST_CHECK(!bnm.bad_sample_mask()(0, 3));
  std::string p = bnm.print_to_string();
  BOOST_CHECK(p.find("BadSampleNoiseModel") != std::string::npos);
  BOOST_CHECK(p.find("Bad sample uncertainty") != std::string::npos);
  BOOST_CHECK(p.find("Underlying noise model") != std::string::npos);
}

BOOST_AUTO_TEST_SUITE_END()
