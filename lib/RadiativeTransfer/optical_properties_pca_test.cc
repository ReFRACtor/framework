#include "unit_test_support.h"
#include "atmosphere_fixture.h"
#include "optical_properties_pca.h"
#include "atmosphere_legacy.h"
#include "fp_serialize_support.h"

#include <blitz/array.h>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(optical_properties_pca, AtmosphereFixture)

BOOST_AUTO_TEST_CASE(pack)
{
  Range ra = Range::all();

  double test_wn = 13179.0;
  int test_chan = 0;

  boost::shared_ptr<OpticalProperties> opt_prop_wrt_rt(new OpticalProperties());
  opt_prop_wrt_rt->initialize(DoubleWithUnit(test_wn, units::inv_cm), test_chan,
                              atm->absorber_ptr(), atm->rayleigh_ptr(),
                              atm->aerosol_ptr());

  ArrayAd<double, 2> packed_data = OpticalPropertiesPca::pack(opt_prop_wrt_rt);

  BOOST_CHECK_MATRIX_CLOSE_TOL(opt_prop_wrt_rt->intermediate_jacobian(),
                               packed_data.jacobian(), 1e-10);

  int packed_idx = 0;

  Array<double, 1> gas_od_expect_val(
      opt_prop_wrt_rt->gas_optical_depth_per_layer().value());
  Array<double, 1> gas_od_extract_val(packed_data.value()(ra, packed_idx));
  BOOST_CHECK_MATRIX_CLOSE_TOL(gas_od_expect_val, gas_od_extract_val, 1e-10);

  packed_idx += 1;

  Array<double, 1> ray_od_expect_val(
      opt_prop_wrt_rt->rayleigh_optical_depth().value());
  Array<double, 1> ray_od_extract_val(packed_data.value()(ra, packed_idx));
  BOOST_CHECK_MATRIX_CLOSE_TOL(ray_od_expect_val, ray_od_extract_val, 1e-10);

  packed_idx += 1;

  for(int aer_idx = 0; aer_idx < opt_prop_wrt_rt->number_aerosol_particles();
      aer_idx++) {
    Array<double, 1> aer_ext_expect_val(
        opt_prop_wrt_rt->aerosol_extinction_optical_depth_per_particle()
            .value()(ra, aer_idx));
    Array<double, 1> aer_ext_extract_val(packed_data.value()(ra, packed_idx));
    BOOST_CHECK_MATRIX_CLOSE_TOL(aer_ext_expect_val, aer_ext_extract_val,
                                 1e-10);

    packed_idx += 1;
  }
}

BOOST_AUTO_TEST_CASE(unpack)
{
  Range ra = Range::all();

  double test_wn = 13179.0;
  int test_chan = 0;

  boost::shared_ptr<OpticalProperties> opt_prop_wrt_rt(new OpticalProperties());
  opt_prop_wrt_rt->initialize(DoubleWithUnit(test_wn, units::inv_cm), test_chan,
                              atm->absorber_ptr(), atm->rayleigh_ptr(),
                              atm->aerosol_ptr());

  ArrayAd<double, 2> packed_data = OpticalPropertiesPca::pack(opt_prop_wrt_rt);

  boost::shared_ptr<AerosolOptical> aerosol =
      boost::dynamic_pointer_cast<AerosolOptical>(atm->aerosol_ptr());

  if(!aerosol) {
    throw Exception("Failed to convert aerosol class to AerosolOptical");
  }

  boost::shared_ptr<OpticalPropertiesPca> opt_prop_up(new OpticalPropertiesPca(
      packed_data, test_wn, aerosol, opt_prop_wrt_rt->number_gas_particles(),
      opt_prop_wrt_rt->number_aerosol_particles()));

  Array<double, 1> ray_od_expect_val(
      opt_prop_wrt_rt->rayleigh_optical_depth().value());
  Array<double, 1> ray_od_unpack_val(
      opt_prop_up->rayleigh_optical_depth().value());
  BOOST_CHECK_MATRIX_CLOSE_TOL(ray_od_expect_val, ray_od_unpack_val, 1e-10);

  Array<double, 2> ray_od_expect_jac(
      opt_prop_wrt_rt->rayleigh_optical_depth().jacobian());
  Array<double, 2> ray_od_unpack_jac(
      opt_prop_up->rayleigh_optical_depth().jacobian());
  BOOST_CHECK_MATRIX_CLOSE_TOL(ray_od_expect_jac, ray_od_unpack_jac, 1e-10);

  Array<double, 1> gas_od_expect_val(
      opt_prop_wrt_rt->gas_optical_depth_per_layer().value());
  Array<double, 1> gas_od_unpack_val(
      opt_prop_up->gas_optical_depth_per_layer().value());
  BOOST_CHECK_MATRIX_CLOSE_TOL(gas_od_expect_val, gas_od_unpack_val, 1e-10);

  Array<double, 2> gas_od_expect_jac(
      opt_prop_wrt_rt->gas_optical_depth_per_layer().jacobian());
  Array<double, 2> gas_od_unpack_jac(
      opt_prop_up->gas_optical_depth_per_layer().jacobian());
  BOOST_CHECK_MATRIX_CLOSE_TOL(gas_od_expect_jac, gas_od_unpack_jac, 1e-10);

  for(int aer_idx = 0; aer_idx < opt_prop_wrt_rt->number_aerosol_particles();
      aer_idx++) {
    Array<double, 1> aer_ext_expect_val(
        opt_prop_wrt_rt->aerosol_extinction_optical_depth_per_particle()
            .value()(ra, aer_idx));
    Array<double, 1> aer_ext_unpack_val(
        opt_prop_up->aerosol_extinction_optical_depth_per_particle().value()(
            ra, aer_idx));
    BOOST_CHECK_MATRIX_CLOSE_TOL(aer_ext_expect_val, aer_ext_unpack_val, 1e-10);

    Array<double, 2> aer_ext_expect_jac(
        opt_prop_wrt_rt->aerosol_extinction_optical_depth_per_particle()
            .jacobian()(ra, aer_idx, ra));
    Array<double, 2> aer_ext_unpack_jac(
        opt_prop_up->aerosol_extinction_optical_depth_per_particle().jacobian()(
            ra, aer_idx, ra));
    BOOST_CHECK_MATRIX_CLOSE_TOL(aer_ext_expect_jac, aer_ext_unpack_jac, 1e-10);
  }

  for(int aer_idx = 0; aer_idx < opt_prop_wrt_rt->number_aerosol_particles();
      aer_idx++) {
    Array<double, 1> aer_sca_expect_val(
        opt_prop_wrt_rt->aerosol_scattering_optical_depth_per_particle()
            .value()(ra, aer_idx));
    Array<double, 1> aer_sca_unpack_val(
        opt_prop_up->aerosol_scattering_optical_depth_per_particle().value()(
            ra, aer_idx));
    BOOST_CHECK_MATRIX_CLOSE_TOL(aer_sca_expect_val, aer_sca_unpack_val, 1e-10);

    Array<double, 2> aer_sca_expect_jac(
        opt_prop_wrt_rt->aerosol_scattering_optical_depth_per_particle()
            .jacobian()(ra, aer_idx, ra));
    Array<double, 2> aer_sca_unpack_jac(
        opt_prop_up->aerosol_scattering_optical_depth_per_particle().jacobian()(
            ra, aer_idx, ra));
    BOOST_CHECK_MATRIX_CLOSE_TOL(aer_sca_expect_jac, aer_sca_unpack_jac, 1e-10);
  }
}

BOOST_AUTO_TEST_CASE(intermediate_variable)
{
  double test_wn = 13179.0;
  int test_chan = 0;

  boost::shared_ptr<AtmosphereLegacy> atm_legacy =
      boost::make_shared<AtmosphereLegacy>(
          atm->absorber_ptr(), atm->pressure_ptr(), atm->temperature_ptr(),
          atm->rayleigh_ptr(), atm->aerosol_ptr(), atm->relative_humidity_ptr(),
          atm->ground(), atm->altitude_ptr(), atm->constant_ptr());
  statev->add_observer(*atm_legacy);
  ArrayAd<double, 2> intermediate_v(
      atm_legacy->intermediate_variable(test_wn, test_chan));

  boost::shared_ptr<OpticalProperties> opt_prop_wrt_rt =
      boost::make_shared<OpticalProperties>();
  opt_prop_wrt_rt->initialize(DoubleWithUnit(test_wn, units::inv_cm), test_chan,
                              atm->absorber_ptr(), atm->rayleigh_ptr(),
                              atm->aerosol_ptr());

  ArrayAd<double, 2> packed_data = OpticalPropertiesPca::pack(opt_prop_wrt_rt);

  BOOST_CHECK_MATRIX_CLOSE_TOL(intermediate_v.value(), packed_data.value(),
                               1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(intermediate_v.jacobian(),
                               packed_data.jacobian(), 1e-10);
}

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(gas_optical_depth_per_particle_not_kept)
{
  double test_wn = 13179.0;
  boost::shared_ptr<OpticalProperties> wrt(new OpticalProperties());
  wrt->initialize(DoubleWithUnit(test_wn, units::inv_cm), 0,
                  atm->absorber_ptr(), atm->rayleigh_ptr(), atm->aerosol_ptr());
  ArrayAd<double, 2> packed_data = OpticalPropertiesPca::pack(wrt);
  boost::shared_ptr<AerosolOptical> aerosol =
      boost::dynamic_pointer_cast<AerosolOptical>(atm->aerosol_ptr());
  BOOST_REQUIRE(aerosol);
  boost::shared_ptr<OpticalPropertiesPca> opt_prop_up(new OpticalPropertiesPca(
      packed_data, test_wn, aerosol, wrt->number_gas_particles(),
      wrt->number_aerosol_particles()));
  CHECK_THROW_EXCEPTION_CONTAINS(opt_prop_up->gas_optical_depth_per_particle(),
                                 "don't have the optical depth of each gas");
  // Writing and reading back uses the default constructor
  if(have_serialize_supported()) {
    boost::shared_ptr<OpticalPropertiesPca> r =
        serialize_read_string<OpticalPropertiesPca>(
            serialize_write_string(opt_prop_up));
    BOOST_CHECK_MATRIX_CLOSE_TOL(r->rayleigh_optical_depth().value(),
                                 opt_prop_up->rayleigh_optical_depth().value(),
                                 1e-12);
    BOOST_CHECK_MATRIX_CLOSE_TOL(
        r->gas_optical_depth_per_layer().value(),
        opt_prop_up->gas_optical_depth_per_layer().value(), 1e-12);
  }
}

// Origin: FD5 (DR16)
BOOST_AUTO_TEST_CASE(pack_needs_rt_variables)
{
  auto wrt =
      boost::make_shared<OpticalProperties>(OpticalProperties::WRT_INPUT);
  wrt->initialize(DoubleWithUnit(13179.0, units::inv_cm), 0,
                  atm->absorber_ptr(), atm->rayleigh_ptr(), atm->aerosol_ptr());
  CHECK_THROW_EXCEPTION_CONTAINS(OpticalPropertiesPca::pack(wrt),
                                 "with respect to the RT variables");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(aerosol_object_needed)
{
  double test_wn = 13179.0;
  boost::shared_ptr<OpticalProperties> wrt(new OpticalProperties());
  wrt->initialize(DoubleWithUnit(test_wn, units::inv_cm), 0,
                  atm->absorber_ptr(), atm->rayleigh_ptr(), atm->aerosol_ptr());
  ArrayAd<double, 2> packed_data = OpticalPropertiesPca::pack(wrt);
  boost::shared_ptr<AerosolOptical> aerosol =
      boost::dynamic_pointer_cast<AerosolOptical>(atm->aerosol_ptr());
  BOOST_REQUIRE(aerosol);
  int naer = wrt->number_aerosol_particles();
  BOOST_REQUIRE(naer > 0);
  boost::shared_ptr<AerosolOptical> no_aerosol;
  CHECK_THROW_EXCEPTION_CONTAINS(
      OpticalPropertiesPca p(packed_data, test_wn, no_aerosol,
                             wrt->number_gas_particles(), naer),
      "Number of aerosols is non zero but aerosol object is null");
  // The Jacobian has a column for each packed property too. Such packed
  // data can't be made: ArrayAd's constructor refuses a Jacobian whose
  // first extents aren't the value's (F0 step 9, bug 17), before
  // OpticalPropertiesPca's own check of it is reached
  {
    Array<double, 3> bad_jac(packed_data.rows(), packed_data.cols() - 1, 2);
    bad_jac = 0.0;
    CHECK_THROW_EXCEPTION_CONTAINS(
        (ArrayAd<double, 2>(packed_data.value().copy(), bad_jac)),
        "Jacobian of shape");
  }
}

// Origin: plan FT9 step 4f, bug list row 146 (the sibling of
// OpticalPropertiesLsi's check)
BOOST_AUTO_TEST_CASE(too_many_aerosols)
{
  // Without a Jacobian only the columns tell the number of aerosols
  double test_wn = 13179.0;
  boost::shared_ptr<OpticalProperties> wrt(new OpticalProperties());
  wrt->initialize(DoubleWithUnit(test_wn, units::inv_cm), 0,
                  atm->absorber_ptr(), atm->rayleigh_ptr(), atm->aerosol_ptr());
  ArrayAd<double, 2> packed_data(
      OpticalPropertiesPca::pack(wrt).value().copy());
  boost::shared_ptr<AerosolOptical> aerosol =
      boost::dynamic_pointer_cast<AerosolOptical>(atm->aerosol_ptr());
  BOOST_REQUIRE(aerosol);
  int naer = wrt->number_aerosol_particles();
  CHECK_THROW_EXCEPTION_CONTAINS(
      OpticalPropertiesPca p(packed_data, test_wn, aerosol,
                             wrt->number_gas_particles(), naer + 1),
      "Packed properties have " + std::to_string(naer + 2) +
          " columns. Expected " + std::to_string(naer + 3));
}

BOOST_AUTO_TEST_SUITE_END()
