#include "unit_test_support.h"

#include "serialized_configuration_fixture.h"
#include "radiance_scaling_sv_fit.h"
#include "radiance_scaling_sv_muses_fit.h"

#include <numeric>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(radiance_scaling_sv_fit,
                         LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  blitz::Array<double, 1> coeff(2);
  coeff = 0.5, 0.0;
  DoubleWithUnit band_ref(0.77, "cm^-1");
  std::string band_name = "ABand";
  RadianceScalingSvFit rs1 = RadianceScalingSvFit(coeff, band_ref, band_name);

  SpectralDomain pixel_grid = config_instrument->pixel_spectral_domain(0);
  std::vector<int> pixel_list;
  pixel_list.reserve(static_cast<std::size_t>(pixel_grid.data().rows()));
  for(int i = 0; i < pixel_grid.data().rows(); i++)
    pixel_list.push_back(i);

  blitz::Array<double, 1> radiance_data(pixel_grid.data().shape());
  radiance_data = 1.0;
  SpectralRange radiance(radiance_data, Unit());

  rs1.apply_correction(pixel_grid, pixel_list, radiance);

  blitz::Array<double, 1> rad_expect(radiance_data.shape());
  rad_expect = 0.5;
  BOOST_CHECK_MATRIX_CLOSE(radiance.data(), rad_expect);

  // Check array ad and more complex coeff
  ArrayAd<double, 1> radiance_data2(pixel_grid.data().shape(), 5);
  radiance_data2.value() = 1.0;
  radiance_data2.jacobian() = 0.0;
  SpectralRange radiance2(radiance_data2, Unit());

  coeff = 0.5, 1e-3;
  RadianceScalingSvFit rs2 = RadianceScalingSvFit(coeff, band_ref, band_name);

  // Set up statevector stuff so that we can properly
  // test the jacobians going through radiance scaling
  StateVector sv;
  sv.add_observer(rs2);
  Array<double, 1> x(5);
  x(Range(0, 1)) = coeff(Range::all());
  sv.update_state(x);

  rs2.apply_correction(pixel_grid, pixel_list, radiance2);

  double band_ref_conv = band_ref.convert_wave(pixel_grid.units()).value;

  for(int i = 0; i < pixel_grid.data().rows(); i++)
    rad_expect(i) =
        coeff(0) + coeff(1) * (pixel_grid.data()(i) - band_ref_conv);
  BOOST_CHECK_MATRIX_CLOSE_TOL(radiance2.data(), rad_expect, 1e-8);

  for(int i = 0; i < pixel_grid.data().rows(); i++) {
    BOOST_CHECK_CLOSE(radiance2.data_ad().jacobian()(i, 0), 1, 1e-7);
    BOOST_CHECK_CLOSE(radiance2.data_ad().jacobian()(i, 1),
                      pixel_grid.data()(i) - band_ref_conv, 1e-7);
  }
}

// Removed from the state vector, the coefficients went to a constant and the
// scaling kept the derivatives of the state it was in.
// Origin: the review of Phase FD, 2026-12-29
BOOST_AUTO_TEST_CASE(removed_from_the_state)
{
  blitz::Array<double, 1> coeff(2), x(2);
  coeff = 0.5, 0.0;
  x = 0.7, 0.0;
  SpectralDomain grid = config_instrument->pixel_spectral_domain(0);
  std::vector<int> pixels(static_cast<std::size_t>(grid.data().rows()));
  std::iota(pixels.begin(), pixels.end(), 0);
  auto check = [&](auto& Scaling, bool Keep) {
    StateVector sv;
    sv.add_observer(Scaling);
    sv.update_state(x);
    sv.remove_observer(Scaling, Keep);
    // A state of another size
    ArrayAd<double, 1> rad(grid.data().rows(), 5);
    rad.value() = 1;
    rad.jacobian() = 0;
    SpectralRange r(rad, Unit());
    BOOST_REQUIRE_NO_THROW(Scaling.apply_correction(grid, pixels, r));
    BOOST_CHECK_CLOSE(r.data()(0), 0.7, 1e-10);
    BOOST_CHECK(all(r.data_ad().jacobian() == 0));
  };
  for(bool keep : {true, false}) {
    RadianceScalingSvFit a(coeff, DoubleWithUnit(0.77, "cm^-1"), "ABand");
    RadianceScalingSvMusesFit b(coeff, DoubleWithUnit(765, "nm"), "ABand");
    check(a, keep);
    check(b, keep);
  }
}

BOOST_AUTO_TEST_CASE(serialization)
{
  blitz::Array<double, 1> coeff(2);
  coeff = 0.5, 0.0;
  DoubleWithUnit band_ref(0.77, "cm^-1");
  std::string band_name = "ABand";
  boost::shared_ptr<RadianceScalingSvFit> rs =
      boost::make_shared<RadianceScalingSvFit>(coeff, band_ref, band_name);
  std::string d = serialize_write_string(rs);
  if(false)
    std::cerr << d;
  boost::shared_ptr<RadianceScalingSvFit> rsr =
      serialize_read_string<RadianceScalingSvFit>(d);
  SpectralDomain pixel_grid = config_instrument->pixel_spectral_domain(0);
  std::vector<int> pixel_list;
  pixel_list.reserve(static_cast<std::size_t>(pixel_grid.data().rows()));
  for(int i = 0; i < pixel_grid.data().rows(); i++)
    pixel_list.push_back(i);

  blitz::Array<double, 1> radiance_data(pixel_grid.data().shape());
  radiance_data = 1.0;
  SpectralRange radiance(radiance_data, Unit());

  rsr->apply_correction(pixel_grid, pixel_list, radiance);

  blitz::Array<double, 1> rad_expect(radiance_data.shape());
  rad_expect = 0.5;
  BOOST_CHECK_MATRIX_CLOSE(radiance.data(), rad_expect);
}

// Origin: plan FT4, triage A13. The identifier, the state vector names,
// the coefficients and their uncertainty through the state vector.
BOOST_AUTO_TEST_CASE(names_and_uncertainty)
{
  blitz::Array<double, 1> coeff(3);
  coeff = 1.0, 0.1, 0.01;
  RadianceScalingSvFit rs(coeff, DoubleWithUnit(13000, "cm^-1"), "ABand");
  BOOST_CHECK_EQUAL(rs.sub_state_identifier(), "radiance_scaling_sv_fit");
  // Not attached: an uncertainty of one 0
  BOOST_CHECK_EQUAL(rs.radiance_scaling_coeff_uncertainty().rows(), 1);
  StateVector sv;
  sv.add_observer(rs);
  blitz::Array<double, 1> x(3);
  x = 0.9, 0.2, 0.03;
  blitz::Array<double, 2> cov(3, 3);
  cov = 0.01, 0, 0, 0, 0.04, 0, 0, 0, 0.09;
  sv.update_state(x, cov);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0), "Radiance Scaling ABand Scale");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(1),
                    "Radiance Scaling ABand Slope, Ref: 13000 cm^-1");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(2),
                    "Radiance Scaling ABand Coefficient 3");
  BOOST_CHECK_MATRIX_CLOSE(rs.radiance_scaling_coeff(), x);
  blitz::Array<double, 1> unc(3);
  unc = 0.1, 0.2, 0.3;
  BOOST_CHECK_MATRIX_CLOSE(rs.radiance_scaling_coeff_uncertainty(), unc);
  BOOST_CHECK_EQUAL(rs.radiance_offset(), 0);
}

// The reference was written with 17 digits, 0.77000000000000002
// Origin: review pass 1, I24
BOOST_AUTO_TEST_CASE(slope_name)
{
  blitz::Array<double, 1> coeff(2);
  coeff = 1, 0;
  RadianceScalingSvFit rs(coeff, DoubleWithUnit(0.77, "micron"), "ABand");
  BOOST_CHECK_EQUAL(rs.state_vector_name_i(1),
                    "Radiance Scaling ABand Slope, Ref: 0.77 micron");
}

BOOST_AUTO_TEST_SUITE_END()
