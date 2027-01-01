#include "ground_fixture.h"
#include "serialized_configuration_fixture.h"
#include "unit_test_support.h"
#include "array_layout_test_support.h"
#include "snapshot_test_support.h"
#include "state_mapping_at_indexes.h"
#include "state_vector.h"

using namespace FullPhysics;
using namespace blitz;
BOOST_FIXTURE_TEST_SUITE(ground_brdf, GroundFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  // Soil
  BOOST_CHECK_CLOSE(brdf_soil->weight(12987, 0).value(), 0.09480519480566728,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->weight(6192, 1).value(), 0.22476780185770623,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->weight(4854, 2).value(), 0.0786407766991033,
                    1e-8);

  BOOST_CHECK_CLOSE(brdf_soil->rahman_factor(0).value(), 0.7, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->rahman_factor(1).value(), 0.8, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->rahman_factor(2).value(), 0.9, 1e-8);

  BOOST_CHECK_CLOSE(brdf_soil->hotspot_parameter(0).value(), 1.0, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->hotspot_parameter(1).value(), 1.1, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->hotspot_parameter(2).value(), 1.2, 1e-8);

  BOOST_CHECK_CLOSE(brdf_soil->asymmetry_parameter(0).value(), 1.3, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->asymmetry_parameter(1).value(), 1.4, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->asymmetry_parameter(2).value(), 1.5, 1e-8);

  BOOST_CHECK_CLOSE(brdf_soil->anisotropy_parameter(0).value(), 1.6, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->anisotropy_parameter(1).value(), 1.7, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->anisotropy_parameter(2).value(), 1.8, 1e-8);

  BOOST_CHECK_CLOSE(brdf_soil->breon_factor(0).value(), 1.9, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->breon_factor(1).value(), 2.0, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->breon_factor(2).value(), 2.1, 1e-8);

  // Veg
  BOOST_CHECK_CLOSE(brdf_veg->weight(12987, 0).value(), 0.09480519480566728,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->weight(6192, 1).value(), 0.22476780185770623,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->weight(4854, 2).value(), 0.0786407766991033,
                    1e-8);

  BOOST_CHECK_CLOSE(brdf_veg->rahman_factor(0).value(), 0.7, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->rahman_factor(1).value(), 0.8, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->rahman_factor(2).value(), 0.9, 1e-8);

  BOOST_CHECK_CLOSE(brdf_veg->hotspot_parameter(0).value(), 1.0, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->hotspot_parameter(1).value(), 1.1, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->hotspot_parameter(2).value(), 1.2, 1e-8);

  BOOST_CHECK_CLOSE(brdf_veg->asymmetry_parameter(0).value(), 1.3, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->asymmetry_parameter(1).value(), 1.4, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->asymmetry_parameter(2).value(), 1.5, 1e-8);

  BOOST_CHECK_CLOSE(brdf_veg->anisotropy_parameter(0).value(), 1.6, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->anisotropy_parameter(1).value(), 1.7, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->anisotropy_parameter(2).value(), 1.8, 1e-8);

  BOOST_CHECK_CLOSE(brdf_veg->breon_factor(0).value(), 1.9, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->breon_factor(1).value(), 2.0, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->breon_factor(2).value(), 2.1, 1e-8);

  // Soil
  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(12987, 0)(0).value(),
                    0.7 * 0.09480519480566728, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(6192, 1)(0).value(),
                    0.8 * 0.22476780185770623, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(4854, 2)(0).value(),
                    0.9 * 0.0786407766991033, 1e-8);

  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(12987, 0)(1).value(), 1.0,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(6192, 1)(1).value(), 1.1,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(4854, 2)(1).value(), 1.2,
                    1e-8);

  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(12987, 0)(2).value(), 1.3,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(6192, 1)(2).value(), 1.4,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(4854, 2)(2).value(), 1.5,
                    1e-8);

  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(12987, 0)(3).value(), 1.6,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(6192, 1)(3).value(), 1.7,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(4854, 2)(3).value(), 1.8,
                    1e-8);

  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(12987, 0)(4).value(),
                    1.9 * 0.09480519480566728, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(6192, 1)(4).value(),
                    2.0 * 0.22476780185770623, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->surface_parameter(4854, 2)(4).value(),
                    2.1 * 0.0786407766991033, 1e-8);

  // Veg
  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(12987, 0)(0).value(),
                    0.7 * 0.09480519480566728, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(6192, 1)(0).value(),
                    0.8 * 0.22476780185770623, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(4854, 2)(0).value(),
                    0.9 * 0.0786407766991033, 1e-8);

  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(12987, 0)(1).value(), 1.0,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(6192, 1)(1).value(), 1.1, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(4854, 2)(1).value(), 1.2, 1e-8);

  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(12987, 0)(2).value(), 1.3,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(6192, 1)(2).value(), 1.4, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(4854, 2)(2).value(), 1.5, 1e-8);

  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(12987, 0)(3).value(), 1.6,
                    1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(6192, 1)(3).value(), 1.7, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(4854, 2)(3).value(), 1.8, 1e-8);

  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(12987, 0)(4).value(),
                    1.9 * 0.09480519480566728, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(6192, 1)(4).value(),
                    2.0 * 0.22476780185770623, 1e-8);
  BOOST_CHECK_CLOSE(brdf_veg->surface_parameter(4854, 2)(4).value(),
                    2.1 * 0.0786407766991033, 1e-8);
}

BOOST_AUTO_TEST_CASE(black_sky_albedo)
{
  double bsa_veg = brdf_veg->black_sky_albedo(0, 0.1);
  // Value calculated in offline tester (same code as in L2, but as an independent program)
  BOOST_CHECK_CLOSE(bsa_veg, -2.82345212639900020046e-02, 1e-10);

  double bsa_soil = brdf_soil->black_sky_albedo(0, 0.1);
  // Value calculated in offline tester (same code as in L2, but as an independent program)
  BOOST_CHECK_CLOSE(bsa_soil, -2.79808069648841521715e-02, 1e-10);
}

BOOST_AUTO_TEST_CASE(albedo)
{
  int spec_idx = 0;
  double sza = 50.0;
  double vza = 45.0;
  double azm = 10.0;

  double alb_veg = brdf_veg->kernel_value(spec_idx, sza, vza, azm);
  BOOST_CHECK_CLOSE(alb_veg, -0.13077020591798197, 1e-8);

  double alb_soil = brdf_soil->kernel_value(spec_idx, sza, vza, azm);
  BOOST_CHECK_CLOSE(alb_soil, -0.12104239120264813, 1e-8);
}

// Origin: plan FT9 step 4f, bug list row 137
BOOST_AUTO_TEST_CASE(bad_sensor_index)
{
  // The index is checked before the reference point is read
  CHECK_THROW_EXCEPTION_CONTAINS(brdf_soil->weight(12987, 3),
                                 "Value:           3");
  CHECK_THROW_EXCEPTION_CONTAINS(brdf_soil->reference_point(3),
                                 "Value:           3");
  CHECK_THROW_EXCEPTION_CONTAINS(brdf_veg->black_sky_albedo(3, 0.1),
                                 "Value:           3");
  CHECK_THROW_EXCEPTION_CONTAINS(brdf_soil->black_sky_albedo(-1, 0.1),
                                 "Value:           -1");
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(parameters_and_covariance)
{
  BOOST_CHECK_EQUAL(brdf_soil->number_weight_parameters(), 2);
  BOOST_CHECK_CLOSE(brdf_soil->weight_intercept(1).value(), 0.2, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->weight_slope(2).value(), 0.6, 1e-8);
  BOOST_CHECK_CLOSE(brdf_soil->refractive_index(0), 1.5, 1e-8);
  BOOST_CHECK(brdf_soil->reference_point(1).units == units::micron);
  REFRACTOR_CHECK_SNAPSHOT("reference_point_1",
                           brdf_soil->reference_point(1).value);
  BOOST_CHECK(check_snapshot("sub_state_identifier",
                             brdf_soil->sub_state_identifier()));
  // No covariance until the state vector sets one
  BOOST_CHECK_EQUAL(brdf_veg->brdf_covariance(0).rows(), 0);
  ArrayAd<double, 1> x(brdf_veg->coefficient().copy());
  Array<double, 2> cov(x.rows(), x.rows());
  cov = 0;
  for(int i = 0; i < x.rows(); ++i)
    cov(i, i) = i + 1;
  brdf_veg->update_sub_state(x, cov);
  Array<double, 2> c1(brdf_veg->brdf_covariance(1));
  BOOST_CHECK_EQUAL(c1.rows(), 7);
  BOOST_CHECK_EQUAL(c1.cols(), 7);
  // The block of the second spectrometer
  for(int i = 0; i < 7; ++i)
    BOOST_CHECK_CLOSE(c1(i, i), 7 + i + 1.0, 1e-8);
  BOOST_CHECK_EQUAL(c1(0, 1), 0.0);
  REFRACTOR_CHECK_SNAPSHOT("brdf_covariance", c1);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(constructor_checks)
{
  Array<double, 2> few(3, 5);
  few = 1.0;
  ArrayWithUnit<double, 1> ref(Array<double, 1>(3), units::micron);
  ref.value = 0.77, 1.6, 2.05;
  std::vector<std::string> bands = {"A", "B", "C"};
  // At least one weight parameter
  CHECK_THROW_EXCEPTION_CONTAINS(GroundBrdfSoil(few, ref, bands),
                                 "Number of parameters in Coeffs: 5 is < 6");
  // One row of coefficients, one reference point and one name per spectrometer
  Array<double, 2> c(2, 7);
  c = 1.0;
  CHECK_THROW_EXCEPTION_CONTAINS(GroundBrdfSoil(c, ref, bands),
                                 "Number of spectrometers in Coeffs: 2 does "
                                 "not match the number in Desc_band_names: 3");
  Array<double, 2> c3(3, 7);
  c3 = 1.0;
  ArrayWithUnit<double, 1> ref2(Array<double, 1>(2), units::micron);
  ref2.value = 0.77, 1.6;
  CHECK_THROW_EXCEPTION_CONTAINS(
      GroundBrdfSoil(c3, ref2, bands),
      "Number of spectrometers in Ref_points: 2 does not match the number in "
      "Desc_band_names: 3");
}

// The coefficients are the same however the array is stored
// Origin: F1 step 5, bug 234
BOOST_AUTO_TEST_CASE(coefficient_layout)
{
  Array<double, 2> c(2, 7);
  c = 10 * tensor::i + tensor::j + 1;
  Array<double, 1> expect(2 * 7);
  expect = 10 * (tensor::i / 7) + tensor::i % 7 + 1;
  Array<double, 1> ref(2);
  ref = 0.77, 1.6;
  ArrayWithUnit<double, 1> ref_points(ref, units::micron);
  std::vector<std::string> names = {"A", "B"};
  for(const Array<double, 2>& a : array_layouts(c)) {
    BOOST_CHECK_MATRIX_CLOSE(
        GroundBrdfVeg(a, ref_points, names).coefficient().value(), expect);
    BOOST_CHECK_MATRIX_CLOSE(
        GroundBrdfSoil(a, ref_points, names).coefficient().value(), expect);
  }
}

// Origin: F1 step 5, bug 234
BOOST_AUTO_TEST_CASE(kernel_parameter_layout)
{
  Array<double, 1> p(5), wide(10);
  p = 1.0, 0.05, -0.1, 0.75, 1e-20;
  wide = 0;
  Array<double, 1> sliced(wide(Range(0, toEnd, 2)));
  sliced = p;
  BOOST_CHECK_EQUAL(GroundBrdfVeg::kernel_value_at_params(sliced, 30, 20, 10),
                    GroundBrdfVeg::kernel_value_at_params(p, 30, 20, 10));
  BOOST_CHECK_EQUAL(GroundBrdfSoil::kernel_value_at_params(sliced, 30, 20, 10),
                    GroundBrdfSoil::kernel_value_at_params(p, 30, 20, 10));
}

// Origin: review pass 1, A8
BOOST_AUTO_TEST_CASE(covariance_of_part_of_the_parameters)
{
  // Two bands of seven parameters, four of each retrieved
  Array<double, 2> coeffs(2, 7);
  coeffs = 0.5;
  Array<double, 1> ref(2);
  ref = 13000, 6200;
  Array<bool, 1> flag(14);
  flag = false;
  for(int b = 0; b < 2; ++b)
    for(int i : {0, 1, 2, 5})
      flag(7 * b + i) = true;
  GroundBrdfSoil g(coeffs, ArrayWithUnit<double, 1>(ref, units::inv_cm),
                   {"A", "B"}, boost::make_shared<StateMappingAtIndexes>(flag));
  StateVector sv;
  sv.add_observer(g);
  Array<double, 1> x(8);
  x = 0.5;
  Array<double, 2> cov(8, 8);
  cov = 0;
  for(int i = 0; i < 8; ++i)
    cov(i, i) = i + 1;
  cov(4, 7) = cov(7, 4) = 0.5;
  sv.update_state(x, cov);
  Array<double, 2> e0(7, 7), e1(7, 7);
  e0 = 0;
  e1 = 0;
  e0(0, 0) = 1;
  e0(1, 1) = 2;
  e0(2, 2) = 3;
  e0(5, 5) = 4;
  e1(0, 0) = 5;
  e1(1, 1) = 6;
  e1(2, 2) = 7;
  e1(5, 5) = 8;
  e1(0, 5) = e1(5, 0) = 0.5;
  // Band 0 had variances of band 1, band 1 was out of bounds
  BOOST_CHECK_MATRIX_CLOSE(g.brdf_covariance(0), e0);
  BOOST_CHECK_MATRIX_CLOSE(g.brdf_covariance(1), e1);
}

// Origin: bug hunt round 1, bug list row 332
BOOST_AUTO_TEST_CASE(bad_index)
{
  // Python can call these with any index
  const int n = brdf_soil->coefficient().rows();
  for(int i : {-1, n})
    CHECK_THROW_EXCEPTION_CONTAINS(brdf_soil->state_vector_name_i(i),
                                   "Value:           " + std::to_string(i));
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(ground_brdf_veg_config, BrdfVegConfigurationFixture)

BOOST_AUTO_TEST_CASE(load_from_config)
{
  Array<double, 1> overall_amp_expt(3);
  overall_amp_expt = 1.5770827726964785, 1.4105140989771507, 1.1222600923273593;

  for(int spec_idx = 0; spec_idx < 3; spec_idx++) {
    // These parameters do not vary by band number or wavenumber
    BOOST_CHECK_CLOSE(
        config_ground->surface_parameter(13000, spec_idx)(0).value(),
        overall_amp_expt(spec_idx), 1e-8);
    BOOST_CHECK_CLOSE(
        config_ground->surface_parameter(13000, spec_idx)(1).value(), 0.05,
        1e-8);
    BOOST_CHECK_CLOSE(
        config_ground->surface_parameter(13000, spec_idx)(2).value(), -0.1,
        1e-8);
    BOOST_CHECK_CLOSE(
        config_ground->surface_parameter(13000, spec_idx)(3).value(), 0.75,
        1e-8);
    BOOST_CHECK_CLOSE(
        config_ground->surface_parameter(13000, spec_idx)(4).value(),
        overall_amp_expt(spec_idx) * 1e-20, 1e-8);
  }
}

BOOST_AUTO_TEST_CASE(kernel_value)
{
  float retrieval_solar_zenith = static_cast<float>(50.0654);
  float retrieval_zenith = static_cast<float>(52.8452);
  float rel_azimuth = static_cast<float>(193.705);

  boost::shared_ptr<GroundBrdfVeg> ground_brdf(
      boost::dynamic_pointer_cast<GroundBrdfVeg>(config_ground));

  float kernel_val = static_cast<float>(ground_brdf->kernel_value(
      0, retrieval_solar_zenith, retrieval_zenith, rel_azimuth));
  BOOST_CHECK_CLOSE(kernel_val, 0.13890424370765686035, 1e-8);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(ground_brdf_soil_config, BrdfSoilConfigurationFixture)

BOOST_AUTO_TEST_CASE(load_from_config)
{
  Array<double, 1> overall_amp_expt(3);
  overall_amp_expt = 1.5770827726964785, 1.4105140989771507, 1.1222600923273593;

  for(int spec_idx = 0; spec_idx < 3; spec_idx++) {
    // These parameters do not vary by band number or wavenumber
    BOOST_CHECK_CLOSE(
        config_ground->surface_parameter(13000, spec_idx)(0).value(),
        overall_amp_expt(spec_idx), 1e-8);
    BOOST_CHECK_CLOSE(
        config_ground->surface_parameter(13000, spec_idx)(1).value(), 0.05,
        1e-8);
    BOOST_CHECK_CLOSE(
        config_ground->surface_parameter(13000, spec_idx)(2).value(), -0.1,
        1e-8);
    BOOST_CHECK_CLOSE(
        config_ground->surface_parameter(13000, spec_idx)(3).value(), 0.75,
        1e-8);
    BOOST_CHECK_CLOSE(
        config_ground->surface_parameter(13000, spec_idx)(4).value(),
        overall_amp_expt(spec_idx) * 1.0e-20, 1e-8);
  }
}

BOOST_AUTO_TEST_CASE(kernel_value)
{
  float retrieval_solar_zenith = static_cast<float>(50.0654);
  float retrieval_zenith = static_cast<float>(52.8452);
  float rel_azimuth = static_cast<float>(193.705);

  boost::shared_ptr<GroundBrdfSoil> ground_brdf(
      boost::dynamic_pointer_cast<GroundBrdfSoil>(config_ground));

  float kernel_val = static_cast<float>(ground_brdf->kernel_value(
      0, retrieval_solar_zenith, retrieval_zenith, rel_azimuth));
  BOOST_CHECK_CLOSE(kernel_val, 0.13890424370765686035, 1e-8);
}

BOOST_AUTO_TEST_SUITE_END()
