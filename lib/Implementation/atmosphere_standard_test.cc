#include "unit_test_support.h"
#include "serialized_configuration_fixture.h"
#include "atmosphere_fixture.h"
#include "generic_object_map.h"

#include "atmosphere_standard.h"
#include "atmosphere_legacy.h"
#include "altitude.h"
#include "fp_serialize_support.h"
#include "snapshot_test_support.h"
#include "surface_temperature_direct.h"
#include "state_vector.h"

#include <blitz/array.h>

using namespace FullPhysics;
using namespace blitz;
BOOST_FIXTURE_TEST_SUITE(atmosphere_standard, AtmosphereFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  IfstreamCs expected_data(test_data_dir() + "expected/atmosphere_standard/rt_parameters_each_layer");
  // Expected values were gotten by running the old Fortran code and
  // extracting out the answer from that.
  Array<double, 1> od_expect, ssa_expect;
  // Pick one level to check, because the matrix is big. No
  // significance in the level we selected here, it was just one in
  // the middle.
  Array<double, 2> scat_momsub_expect;
  expected_data >> scat_momsub_expect;
  expected_data >> od_expect;
  expected_data >> ssa_expect;
  BOOST_CHECK_MATRIX_CLOSE_TOL(atm->optical_depth_wrt_rt(12929.94, 0).value(), od_expect, 1e-6);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (atm->single_scattering_albedo_wrt_rt(12929.94, 0).value(), ssa_expect, 1e-6);
  BOOST_CHECK_CLOSE(atm->column_optical_depth(12929.94, 0, "O2").value(), 0.00018824861591009646, 1e-4);
  BOOST_CHECK_CLOSE(atm->column_optical_depth(12929.94, 0, "H2O").value(), 3.459804510441169e-06, 1e-4);
  Array<double, 2> scat_momsub
    (atm->phase_function_moments_wrt_rt(12929.94, 0, 4, 1).value()
     (Range::all(), 9, Range::all()));
  BOOST_CHECK_MATRIX_CLOSE_TOL(scat_momsub, 
                               scat_momsub_expect, 1e-4);
  expected_data >> scat_momsub_expect;
  expected_data >> od_expect;
  expected_data >> ssa_expect;
  BOOST_CHECK_MATRIX_CLOSE_TOL(atm->optical_depth_wrt_rt(12930.30, 0).value(), od_expect, 2e-6);
  BOOST_CHECK_MATRIX_CLOSE_TOL(atm->single_scattering_albedo_wrt_rt(12930.30, 0).value(), ssa_expect, 1e-6);
  BOOST_CHECK_CLOSE(atm->column_optical_depth(12930.30, 0, "O2").value(), 0.00019080438913330467, 1e-4);
  BOOST_CHECK_CLOSE(atm->column_optical_depth(12930.30, 0, "H2O").value(), 5.6828474797889968e-06, 1e-4);
  Array<double, 2> scat_momsub2(atm->phase_function_moments_wrt_rt(12930.30, 0, 4, 1).value()
                                (Range::all(), 9, Range::all()));
  BOOST_CHECK_MATRIX_CLOSE_TOL(scat_momsub2, 
                               scat_momsub_expect, 1e-4);
}

BOOST_AUTO_TEST_CASE(rayleigh_atmosphere)
{
  // There are three ways to get a Rayleigh atmosphere.
  // We check that leaving out the aerosol (null pointer),
  // defining a aerosol object with no aerosols defined, and
  // simply having the aerosol extinction set to 0 all give
  // the same results.

  boost::shared_ptr<AtmosphereStandard> atm_zeroext = atm->clone();
  // Set state vector so that the extinction coefficient of
  // atm_zeroext is 0. 
  StateVector sv;
  sv.add_observer(*atm_zeroext);
  atm_zeroext->attach_children_to_sv(sv);
  sv.update_state(config_initial_guess->initial_guess());
  blitz::Array<double, 1> sv_value = sv.state();
  for(int i = 0; i < sv.state_vector_name().rows(); ++i) {
    std::cerr << sv.state_vector_name()(i) << std::endl;
    if(sv.state_vector_name()(i).find("Aerosol Ext") != std::string::npos)
      sv_value(i) = 1e-20;
  }
  sv.update_state(sv_value);

  // Leave out the aerosol (null pointer)
  boost::shared_ptr<Pressure> pressure_clone = atm->pressure_ptr()->clone();
  boost::shared_ptr<Temperature> temperature_clone =
    atm->temperature_ptr()->clone();
  boost::shared_ptr<Rayleigh> rayleigh_clone = atm->rayleigh_ptr()->clone();
  boost::shared_ptr<Ground> ground_clone = atm->ground()->clone();
  std::vector<boost::shared_ptr<Altitude> > alt_clone;
  BOOST_FOREACH(const boost::shared_ptr<Altitude>& a, atm->altitude_ptr())
    alt_clone.push_back(a->clone());
  boost::shared_ptr<Absorber> absorber_clone =
    atm->absorber_ptr()->clone();
  boost::shared_ptr<RelativeHumidity> rh_clone =
    atm->relative_humidity_ptr()->clone();
  boost::shared_ptr<AerosolOptical> aerosol_null;
  boost::shared_ptr<AtmosphereStandard> 
    atm_rayleigh(new AtmosphereStandard(absorber_clone,
                                   pressure_clone,
                                   temperature_clone,
                                   rayleigh_clone,
                                   aerosol_null,
                                   rh_clone,
                                   ground_clone,
                                   alt_clone,
                                   atm->constant_ptr()));

  // Create an aerosol object with no aerosols defined
  std::vector<boost::shared_ptr<AerosolExtinction> > empty_aext;
  std::vector<boost::shared_ptr<AerosolProperty> >   empty_aprop;
  pressure_clone = atm->pressure_ptr()->clone();
  temperature_clone = atm->temperature_ptr()->clone();
  rayleigh_clone = atm->rayleigh_ptr()->clone();
  ground_clone = atm->ground()->clone();
  alt_clone.clear();
  BOOST_FOREACH(const boost::shared_ptr<Altitude>& a, atm->altitude_ptr()) {
    alt_clone.push_back(a->clone());
  }
  absorber_clone =  atm->absorber_ptr()->clone();
  rh_clone = atm->relative_humidity_ptr()->clone();

  boost::shared_ptr<AerosolOptical> no_aerosol = boost::make_shared<AerosolOptical>(empty_aext,
                                                  empty_aprop,
                                                  pressure_clone,
                                                  rh_clone);
  boost::shared_ptr<AtmosphereStandard>
    atm_no_aerosol(new AtmosphereStandard(absorber_clone,
                                   pressure_clone,
                                   temperature_clone,
                                   rayleigh_clone,
                                   no_aerosol,
                                   rh_clone,
                                   ground_clone,
                                   alt_clone,
                                   atm->constant_ptr()));

  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->ground()->surface_parameter(12929.94, 0).value(),
                           atm_zeroext->ground()->surface_parameter(12929.94, 0).value());
  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->ground()->surface_parameter(12929.94, 0).value(),
                           atm_no_aerosol->ground()->surface_parameter(12929.94, 0).value());
  BOOST_CHECK_EQUAL(atm_rayleigh->number_spectrometer(),
                    atm_zeroext->number_spectrometer());
  BOOST_CHECK_EQUAL(atm_rayleigh->number_spectrometer(),
                    atm_no_aerosol->number_spectrometer());
  BOOST_CHECK_EQUAL(atm_rayleigh->number_layer(),
                    atm_zeroext->number_layer());
  BOOST_CHECK_EQUAL(atm_rayleigh->number_layer(),
                    atm_no_aerosol->number_layer());

  add_file_to_cleanup("atm_rayleigh.new");
  std::ofstream of_rayleigh("atm_rayleigh.new");
  of_rayleigh << *atm_rayleigh << std::endl;

  add_file_to_cleanup("atm_zeroext.new");
  std::ofstream of_zeroext("atm_zeroext.new");
  of_zeroext << *atm_zeroext << std::endl;

  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->optical_depth_wrt_rt(12929.94, 0).value(),
                           atm_zeroext->optical_depth_wrt_rt(12929.94, 0).value());
  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->optical_depth_wrt_rt(12929.94, 0).value(),
                           atm_no_aerosol->optical_depth_wrt_rt(12929.94, 0).value());
  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->single_scattering_albedo_wrt_rt(12929.94, 0).value(), 
                           atm_zeroext->single_scattering_albedo_wrt_rt(12929.94, 0).value());
  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->single_scattering_albedo_wrt_rt(12929.94, 0).value(),
                           atm_no_aerosol->single_scattering_albedo_wrt_rt(12929.94, 0).value());
  BOOST_CHECK_CLOSE
    (atm_rayleigh->column_optical_depth(12929.94, 0, "O2").value(), 
     atm_zeroext->column_optical_depth(12929.94, 0, "O2").value(), 
     1e-6);
  BOOST_CHECK_CLOSE
    (atm_rayleigh->column_optical_depth(12929.94, 0, "O2").value(),
     atm_no_aerosol->column_optical_depth(12929.94, 0, "O2").value(),
     1e-6);
  BOOST_CHECK_CLOSE
    (atm_rayleigh->column_optical_depth(12929.94, 0, "H2O").value(),
     atm_zeroext->column_optical_depth(12929.94, 0, "H2O").value(),
     1e-6);
  BOOST_CHECK_CLOSE
    (atm_rayleigh->column_optical_depth(12929.94, 0, "H2O").value(),
     atm_no_aerosol->column_optical_depth(12929.94, 0, "H2O").value(),
     1e-6);
  Range r1(0,atm_rayleigh->phase_function_moments_wrt_rt(12738.853381475927, 0).rows() - 1);
  Range r2(0,
           atm_rayleigh->phase_function_moments_wrt_rt(12738.853381475927, 0).depth() - 1);
  Range ra = Range::all();
  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->phase_function_moments_wrt_rt(12929.94, 0).value(),
                           atm_zeroext->phase_function_moments_wrt_rt(12929.94, 0).value()(r1, ra, r2));
  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->phase_function_moments_wrt_rt(12929.94, 0).value(),
                           atm_no_aerosol->phase_function_moments_wrt_rt(12929.94, 0).value()(r1, ra, r2));
}

BOOST_AUTO_TEST_CASE(uplooking_atmosphere)
{
  // We check that leaving out the ground gives the same results 
  boost::shared_ptr<Pressure> pressure_clone = atm->pressure_ptr()->clone();
  boost::shared_ptr<Temperature> temperature_clone =
    atm->temperature_ptr()->clone();
  boost::shared_ptr<Rayleigh> rayleigh_clone = atm->rayleigh_ptr()->clone();
  boost::shared_ptr<Aerosol> aerosol_clone =
    atm->aerosol_ptr()->clone();
  std::vector<boost::shared_ptr<Altitude> > alt_clone;
  BOOST_FOREACH(const boost::shared_ptr<Altitude>& a, atm->altitude_ptr())
    alt_clone.push_back(a->clone());
  boost::shared_ptr<Absorber> absorber_clone =
    atm->absorber_ptr()->clone();
  boost::shared_ptr<RelativeHumidity> rh_clone =
    atm->relative_humidity_ptr()->clone();
  boost::shared_ptr<Ground> ground_null;
  boost::shared_ptr<AtmosphereStandard> 
    atm_uplooking(new AtmosphereStandard(absorber_clone,
                                    pressure_clone,
                                    temperature_clone,
                                    rayleigh_clone,
                                    aerosol_clone,
                                    rh_clone,
                                    ground_null,
                                    alt_clone,
                                    atm->constant_ptr()));
  boost::shared_ptr<StateVector> sv_uplooking(new StateVector());
  attach_atmosphere_to_sv(atm_uplooking, sv_uplooking);

  BOOST_CHECK_EQUAL(atm_uplooking->number_spectrometer(),
                    atm->number_spectrometer());
  BOOST_CHECK_EQUAL(atm_uplooking->number_layer(),
                    atm->number_layer());

  BOOST_CHECK_MATRIX_CLOSE(atm_uplooking->optical_depth_wrt_rt(12929.94, 0).value(),
                           atm->optical_depth_wrt_rt(12929.94, 0).value());
  BOOST_CHECK_MATRIX_CLOSE(atm_uplooking->single_scattering_albedo_wrt_rt(12929.94, 0).value(),
                           atm->single_scattering_albedo_wrt_rt(12929.94, 0).value());
  BOOST_CHECK_CLOSE
    (atm_uplooking->column_optical_depth(12929.94, 0, "O2").value(), 
     atm->column_optical_depth(12929.94, 0, "O2").value(), 1e-6);
  BOOST_CHECK_CLOSE
    (atm_uplooking->column_optical_depth(12929.94, 0, "H2O").value(),
     atm->column_optical_depth(12929.94, 0, "H2O").value(),
     1e-6);

  ArrayAd<double, 3> pf_up(atm_uplooking->phase_function_moments_wrt_rt(12929.94, 0));
  ArrayAd<double, 3> pf_gnd(atm->phase_function_moments_wrt_rt(12929.94, 0));
  BOOST_CHECK_MATRIX_CLOSE(pf_up.value(), pf_gnd.value());
  BOOST_CHECK_MATRIX_CLOSE(pf_up.jacobian(), pf_gnd.jacobian());

  Array<double, 2> l_opdel_uplooking = atm_uplooking->optical_depth_wrt_rt(12929.94, 0).jacobian();
  Array<double, 2> l_opdel = atm->optical_depth_wrt_rt(12929.94, 0).jacobian();

  Array<double, 2> l_ssa_uplooking = atm_uplooking->single_scattering_albedo_wrt_rt(12929.94, 0).jacobian();
  Array<double, 2> l_ssa = atm->single_scattering_albedo_wrt_rt(12929.94, 0).jacobian();

  BOOST_CHECK_MATRIX_CLOSE(l_opdel_uplooking, l_opdel);
  BOOST_CHECK_MATRIX_CLOSE(l_ssa_uplooking, l_ssa);
}

BOOST_AUTO_TEST_CASE(no_aerosols)
{
  // We check that leaving out the aerosol gives the same results as
  // having no aerosols particles defined.


  // Create an AerosolOptical object with no aerosols in it
  boost::shared_ptr<Pressure> pressure_clone = atm->pressure_ptr()->clone();
  boost::shared_ptr<RelativeHumidity> rh_clone = atm->relative_humidity_ptr()->clone();
  std::vector<boost::shared_ptr<AerosolExtinction> > empty_aext;
  std::vector<boost::shared_ptr<AerosolProperty> >   empty_aprop;
  boost::shared_ptr<AerosolOptical> no_aerosol = boost::make_shared<AerosolOptical>(empty_aext,
                                                  empty_aprop,
                                                  pressure_clone,
                                                  rh_clone);

  boost::shared_ptr<Temperature> temperature_clone =
    atm->temperature_ptr()->clone();
  boost::shared_ptr<Rayleigh> rayleigh_clone = atm->rayleigh_ptr()->clone();
  boost::shared_ptr<Ground> ground_clone = atm->ground()->clone();
  std::vector<boost::shared_ptr<Altitude> > alt_clone;
  BOOST_FOREACH(const boost::shared_ptr<Altitude>& a, atm->altitude_ptr())
    alt_clone.push_back(a->clone());
  boost::shared_ptr<Absorber> absorber_clone =
    atm->absorber_ptr()->clone();

  boost::shared_ptr<AtmosphereStandard>
    atm_no_aerosol(new AtmosphereStandard(absorber_clone,
                                   pressure_clone,
                                   temperature_clone,
                                   rayleigh_clone,
                                   no_aerosol,
                                   rh_clone,
                                   ground_clone,
                                   alt_clone,
                                   atm->constant_ptr()));

  boost::shared_ptr<AerosolOptical> aerosol_null;
  boost::shared_ptr<AtmosphereStandard>
    atm_rayleigh(new AtmosphereStandard(absorber_clone,
                                   pressure_clone,
                                   temperature_clone,
                                   rayleigh_clone,
                                   aerosol_null,
                                   rh_clone,
                                   ground_clone,
                                   alt_clone,
                                   atm->constant_ptr()));
  /*

  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->ground()->surface_parameter(12929.94, 0).value(),
                           no_aerosol->ground()->surface_parameter(12929.94, 0).value());
  BOOST_CHECK_EQUAL(atm_rayleigh->number_spectrometer(),
                    no_aerosol->number_spectrometer());
  BOOST_CHECK_EQUAL(atm_rayleigh->number_layer(),
                    no_aerosol->number_layer());
  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->optical_depth_wrt_rt(12929.94, 0).value(),
                           no_aerosol->optical_depth_wrt_rt(12929.94, 0).value());
  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->single_scattering_albedo_wrt_rt(12929.94, 0).value(),
                           no_aerosol->single_scattering_albedo_wrt_rt(12929.94, 0).value());
  BOOST_CHECK_CLOSE
    (atm_rayleigh->column_optical_depth(12929.94, 0, "O2").value(),
     no_aerosol->column_optical_depth(12929.94, 0, "O2").value(),
     1e-6);
  BOOST_CHECK_CLOSE
    (atm_rayleigh->column_optical_depth(12929.94, 0, "H2O").value(),
     no_aerosol->column_optical_depth(12929.94, 0, "H2O").value(),
     1e-6);
  Range r1(0,atm_rayleigh->phase_function_moments_wrt_rt(12738.853381475927, 0).rows() - 1);
  Range r2(0,
           atm_rayleigh->phase_function_moments_wrt_rt(12738.853381475927, 0).depth() - 1);
  Range ra = Range::all();
  BOOST_CHECK_MATRIX_CLOSE(atm_rayleigh->phase_function_moments_wrt_rt(12929.94, 0).value(),
                           no_aerosol->phase_function_moments_wrt_rt(12929.94, 0).value()(r1, ra, r2));
                           */
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(constructor_variants)
{
  // The constructors that leave out the optional parts (aerosol, ground,
  // surface temperature), made of the parts of atm.
  double wn = 12929.94;
  int nspec = atm->number_spectrometer();
  Array<double, 1> st(nspec);
  st = 288.0;
  boost::shared_ptr<SurfaceTemperature> surf =
    boost::make_shared<SurfaceTemperatureDirect>(ArrayWithUnit<double, 1>(st, units::K));
  boost::shared_ptr<Absorber> ab = atm->absorber_ptr();
  boost::shared_ptr<Pressure> p = atm->pressure_ptr();
  boost::shared_ptr<Temperature> t = atm->temperature_ptr();
  boost::shared_ptr<Rayleigh> r = atm->rayleigh_ptr();
  boost::shared_ptr<Aerosol> ae = atm->aerosol_ptr();
  boost::shared_ptr<RelativeHumidity> rh = atm->relative_humidity_ptr();
  boost::shared_ptr<Ground> g = atm->ground();
  const std::vector<boost::shared_ptr<Altitude> >& alt = atm->altitude_ptr();
  boost::shared_ptr<Constant> c = atm->constant_ptr();
  Array<double, 1> od(atm->optical_depth_wrt_rt(wn, 0).value().copy());
  BOOST_CHECK(!atm->rayleigh_only_atmosphere());

  AtmosphereStandard all(ab, p, t, r, ae, rh, g, surf, alt, c);
  BOOST_CHECK_MATRIX_CLOSE(all.optical_depth_wrt_rt(wn, 0).value(), od);
  BOOST_CHECK(all.ground() == g);
  BOOST_CHECK(!all.rayleigh_only_atmosphere());
  // The thermal blackbody needs the surface temperature
  check_snapshot_ad("surface_blackbody", all.surface_blackbody(6000, 0));
  check_snapshot_ad("atmosphere_blackbody", all.atmosphere_blackbody(6000, 0));
  BOOST_CHECK_EQUAL(all.atmosphere_blackbody(6000, 0).rows(), p->number_level());

  AtmosphereStandard no_ground(ab, p, t, r, ae, rh, alt, c);
  BOOST_CHECK(!no_ground.ground());
  BOOST_CHECK_MATRIX_CLOSE(no_ground.optical_depth_wrt_rt(wn, 0).value(), od);

  AtmosphereStandard no_aer_st(ab, p, t, r, rh, g, surf, alt, c);
  BOOST_CHECK(no_aer_st.rayleigh_only_atmosphere());
  AtmosphereStandard no_aer(ab, p, t, r, rh, g, alt, c);
  BOOST_CHECK(no_aer.rayleigh_only_atmosphere());
  BOOST_CHECK(no_aer.ground() == g);
  AtmosphereStandard minimal(ab, p, t, r, rh, alt, c);
  BOOST_CHECK(minimal.rayleigh_only_atmosphere());
  BOOST_CHECK(!minimal.ground());
  BOOST_CHECK_MATRIX_CLOSE(no_aer_st.optical_depth_wrt_rt(wn, 0).value(),
                           no_aer.optical_depth_wrt_rt(wn, 0).value());
  BOOST_CHECK_MATRIX_CLOSE(minimal.optical_depth_wrt_rt(wn, 0).value(),
                           no_aer.optical_depth_wrt_rt(wn, 0).value());
  REFRACTOR_CHECK_SNAPSHOT("rayleigh_only_optical_depth",
                           no_aer.optical_depth_wrt_rt(wn, 0).value());
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(set_aerosol_and_timer)
{
  double wn = 12929.94;
  Array<double, 1> od(atm->optical_depth_wrt_rt(wn, 0).value().copy());
  boost::shared_ptr<Aerosol> ae = atm->aerosol_ptr()->clone();
  atm->set_aerosol(ae, *statev);
  BOOST_CHECK(atm->aerosol_ptr() == ae);
  BOOST_CHECK_MATRIX_CLOSE(atm->optical_depth_wrt_rt(wn, 0).value(), od);
  atm->reset_timer();
  BOOST_CHECK(!atm->timer_info().empty());
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(error_checks)
{
  boost::shared_ptr<Absorber> ab = atm->absorber_ptr();
  boost::shared_ptr<Pressure> p = atm->pressure_ptr();
  boost::shared_ptr<Temperature> t = atm->temperature_ptr();
  boost::shared_ptr<Rayleigh> r = atm->rayleigh_ptr();
  boost::shared_ptr<RelativeHumidity> rh = atm->relative_humidity_ptr();
  std::vector<boost::shared_ptr<Altitude> > alt = atm->altitude_ptr();
  boost::shared_ptr<Constant> c = atm->constant_ptr();
  // No surface temperature, no thermal surface blackbody
  CHECK_THROW_EXCEPTION_CONTAINS(atm->surface_blackbody(6000, 0),
                                 "Cannot compute surface_blackbody");
  // The required parts can't be null
  CHECK_THROW_EXCEPTION_CONTAINS
    (AtmosphereStandard(boost::shared_ptr<Absorber>(), p, t, r, rh, alt, c),
     "Absorber is not allowed to be null");
  CHECK_THROW_EXCEPTION_CONTAINS
    (AtmosphereStandard(ab, boost::shared_ptr<Pressure>(), t, r, rh, alt, c),
     "Pressure is not allowed to be null");
  CHECK_THROW_EXCEPTION_CONTAINS
    (AtmosphereStandard(ab, p, boost::shared_ptr<Temperature>(), r, rh, alt, c),
     "Temperature is not allowed to be null");
  alt[0].reset();
  CHECK_THROW_EXCEPTION_CONTAINS(AtmosphereStandard(ab, p, t, r, rh, alt, c),
                                 "Altitude is not allowed to be null");
}

BOOST_AUTO_TEST_CASE(legacy)
{
    double test_wn = 13179.0;
    int test_chan = 0;

    boost::shared_ptr<AtmosphereLegacy> atm_legacy
        (new AtmosphereLegacy(atm->absorber_ptr(), atm->pressure_ptr(), atm->temperature_ptr(), atm->rayleigh_ptr(),
                              atm->aerosol_ptr(), atm->relative_humidity_ptr(), atm->ground(), 
                              atm->altitude_ptr(), atm->constant_ptr()));

    // Total optical depth
    BOOST_CHECK_MATRIX_CLOSE_TOL(atm_legacy->optical_depth_wrt_state_vector(test_wn, test_chan).value(), 
                                 atm->optical_depth_wrt_state_vector(test_wn, test_chan).value(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(atm_legacy->optical_depth_wrt_state_vector(test_wn, test_chan).jacobian(), 
                                 atm->optical_depth_wrt_state_vector(test_wn, test_chan).jacobian(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(atm_legacy->optical_depth_wrt_rt(test_wn, test_chan).value(), 
                                 atm->optical_depth_wrt_rt(test_wn, test_chan).value(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(atm_legacy->optical_depth_wrt_rt(test_wn, test_chan).jacobian(), 
                                 atm->optical_depth_wrt_rt(test_wn, test_chan).jacobian(), 1e-10);

    // Column optical depth
    BOOST_CHECK_CLOSE(atm_legacy->column_optical_depth(test_wn, test_chan, "O2").value(), 
                      atm->column_optical_depth(test_wn, test_chan, "O2").value(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(atm_legacy->column_optical_depth(test_wn, test_chan, "O2").gradient(), 
                                 atm->column_optical_depth(test_wn, test_chan, "O2").gradient(), 1e-10);

    ArrayAd<double, 2> gas_od_per_part(atm->optical_properties(test_wn, test_chan)->gas_optical_depth_per_particle());

    // Single scattering albedo
    BOOST_CHECK_MATRIX_CLOSE_TOL(atm_legacy->single_scattering_albedo_wrt_state_vector(test_wn, test_chan).value(), 
                                 atm->single_scattering_albedo_wrt_state_vector(test_wn, test_chan).value(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(atm_legacy->single_scattering_albedo_wrt_state_vector(test_wn, test_chan).jacobian(),
                                 atm->single_scattering_albedo_wrt_state_vector(test_wn, test_chan).jacobian(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(atm_legacy->single_scattering_albedo_wrt_rt(test_wn, test_chan).value(), 
                                 atm->single_scattering_albedo_wrt_rt(test_wn, test_chan).value(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(atm_legacy->single_scattering_albedo_wrt_rt(test_wn, test_chan).jacobian(),
                                 atm->single_scattering_albedo_wrt_rt(test_wn, test_chan).jacobian(), 1e-10);

    // Total pf which include rayleigh portion which is not exposed by Atmosphere interface
    ArrayAd<double, 3> tot_pf_wrt_sv_expt_1 = atm_legacy->phase_function_moments_wrt_state_vector(test_wn, test_chan);
    ArrayAd<double, 3> tot_pf_wrt_sv_calc_1 = atm->phase_function_moments_wrt_state_vector(test_wn, test_chan);

    BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_wrt_sv_expt_1.value(), tot_pf_wrt_sv_calc_1.value(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_wrt_sv_expt_1.jacobian(), tot_pf_wrt_sv_calc_1.jacobian(), 1e-10);

    ArrayAd<double, 3> tot_pf_wrt_rt_expt_1 = atm_legacy->phase_function_moments_wrt_rt(test_wn, test_chan);
    ArrayAd<double, 3> tot_pf_wrt_rt_calc_1 = atm->phase_function_moments_wrt_rt(test_wn, test_chan);

    BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_wrt_rt_expt_1.value(), tot_pf_wrt_rt_calc_1.value(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_wrt_rt_expt_1.jacobian(), tot_pf_wrt_rt_calc_1.jacobian(), 1e-10);

    // Check that phase function can be recomputed with a different number of moments and scattering
    ArrayAd<double, 3> tot_pf_wrt_sv_expt_2 = atm_legacy->phase_function_moments_wrt_state_vector(test_wn, test_chan, 200, 1);
    ArrayAd<double, 3> tot_pf_wrt_sv_calc_2 = atm->phase_function_moments_wrt_state_vector(test_wn, test_chan, 200, 1);

    BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_wrt_sv_expt_2.value(), tot_pf_wrt_sv_calc_2.value(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_wrt_sv_expt_2.jacobian(), tot_pf_wrt_sv_calc_2.jacobian(), 1e-10);

    ArrayAd<double, 3> tot_pf_wrt_rt_expt_2 = atm_legacy->phase_function_moments_wrt_rt(test_wn, test_chan, 200, 1);
    ArrayAd<double, 3> tot_pf_wrt_rt_calc_2 = atm->phase_function_moments_wrt_rt(test_wn, test_chan, 200, 1);

    BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_wrt_rt_expt_2.value(), tot_pf_wrt_rt_calc_2.value(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_wrt_rt_expt_2.jacobian(), tot_pf_wrt_rt_calc_2.jacobian(), 1e-10);

}

// Origin: F0 step 9, bug 99
BOOST_AUTO_TEST_CASE(column_optical_depth_bad_arguments)
{
  // A gas the absorber doesn't have and a sensor outside the
  // atmosphere's are refused, naming them
  boost::shared_ptr<AtmosphereLegacy> atm_legacy
    (new AtmosphereLegacy(atm->absorber_ptr(), atm->pressure_ptr(), atm->temperature_ptr(), atm->rayleigh_ptr(),
                          atm->aerosol_ptr(), atm->relative_humidity_ptr(), atm->ground(), 
                          atm->altitude_ptr(), atm->constant_ptr()));
  for(RtAtmosphere* a : {(RtAtmosphere*) atm.get(), (RtAtmosphere*) atm_legacy.get()}) {
    CHECK_THROW_EXCEPTION_CONTAINS(a->column_optical_depth(13179.0, 0, "XX"),
                                   "Gas named XX is not in the absorber");
    CHECK_THROW_EXCEPTION_CONTAINS(a->column_optical_depth(13179.0, 99, "O2"),
                                   "Value:           99");
    CHECK_THROW_EXCEPTION_CONTAINS(a->column_optical_depth(13179.0, -1, "O2"),
                                   "Value:           -1");
    BOOST_CHECK(a->column_optical_depth(13179.0, 0, "O2").value() > 0);
  }
}

BOOST_AUTO_TEST_CASE(serialization)
{
  if(!have_serialize_supported())
    return;
  boost::shared_ptr<GenericObjectMap> m =
    boost::make_shared<GenericObjectMap>();
  (*m)["atm"] = atm;
  (*m)["statev" ] = statev;
  std::string d = serialize_write_string(m);
  if(false)
    std::cerr << d;
  boost::shared_ptr<GenericObjectMap> mr =
    serialize_read_string<GenericObjectMap>(d);
  boost::shared_ptr<AtmosphereStandard> atmr =
    mr->get<AtmosphereStandard>("atm");
  BOOST_CHECK_MATRIX_CLOSE_TOL(atm->optical_depth_wrt_rt(12929.94, 0).value(),
			       atmr->optical_depth_wrt_rt(12929.94, 0).value(),
			       1e-6);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (atm->single_scattering_albedo_wrt_rt(12929.94, 0).value(),
     atmr->single_scattering_albedo_wrt_rt(12929.94, 0).value(),
     1e-6);
  BOOST_CHECK_CLOSE(atm->column_optical_depth(12929.94, 0, "O2").value(),
		    atmr->column_optical_depth(12929.94, 0, "O2").value(),
		    1e-4);
  BOOST_CHECK_CLOSE(atm->column_optical_depth(12929.94, 0, "H2O").value(),
		    atmr->column_optical_depth(12929.94, 0, "H2O").value(),
		    1e-4);
  Array<double, 2> scat_momsub
    (atm->phase_function_moments_wrt_rt(12929.94, 0, 4, 1).value()
     (Range::all(), 9, Range::all()));
  Array<double, 2> scat_momsub2
    (atmr->phase_function_moments_wrt_rt(12929.94, 0, 4, 1).value()
     (Range::all(), 9, Range::all()));
  BOOST_CHECK_MATRIX_CLOSE_TOL(scat_momsub, scat_momsub2, 1e-4);
  BOOST_CHECK_MATRIX_CLOSE_TOL(atm->optical_depth_wrt_rt(12930.30, 0).value(),
			       atmr->optical_depth_wrt_rt(12930.30, 0).value(),
			       2e-6);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (atm->single_scattering_albedo_wrt_rt(12930.30, 0).value(),
     atmr->single_scattering_albedo_wrt_rt(12930.30, 0).value(), 1e-6);
  BOOST_CHECK_CLOSE(atm->column_optical_depth(12930.30, 0, "O2").value(),
		    atmr->column_optical_depth(12930.30, 0, "O2").value(),
		    1e-4);
  BOOST_CHECK_CLOSE(atm->column_optical_depth(12930.30, 0, "H2O").value(),
		    atmr->column_optical_depth(12930.30, 0, "H2O").value(),
		    1e-4);
  boost::shared_ptr<StateVector> statevr =
    mr->get<StateVector>("statev");
}

namespace {
// The column optical depth of a gas computed from the absorber
double column_od_reference(const Absorber& A, double Wn, int Spec_index,
                           const std::string& Gas)
{
  Array<double, 2> t(A.optical_depth_each_layer(Wn, Spec_index).value());
  return sum(t(Range::all(), A.gas_index(Gas)));
}
}

// Origin: F0 step 9, bug 39. The total and column optical depth caches
// were keyed on the wavenumber alone: asked for one sensor right after
// another at the same wavenumber, they returned the first sensor's
// values. The sensors differ here through the gravity at each band's
// latitude.
BOOST_AUTO_TEST_CASE(caches_follow_the_sensor)
{
  double wn = 13000.0;
  int nspec = atm->number_spectrometer();
  BOOST_REQUIRE(nspec >= 2);
  // Each sensor's values: optical_properties starts again for a new
  // sensor, and the absorber has no cache across sensors.
  std::vector<ArrayAd<double, 1> > od_ref;
  std::vector<double> col_ref;
  for(int s = 0; s < nspec; ++s) {
    od_ref.push_back(atm->optical_properties(wn, s)->total_optical_depth().copy());
    col_ref.push_back(column_od_reference(*atm->absorber_ptr(), wn, s, "O2"));
  }
  // The test means something only if the sensors differ
  BOOST_REQUIRE(any(od_ref[0].value() != od_ref[1].value()));
  BOOST_REQUIRE(col_ref[0] != col_ref[1]);
  for(int s : {0, 1, 1, 0, 2, 0}) {
    if(s >= nspec)
      continue;
    BOOST_TEST_CONTEXT("sensor " << s) {
      ArrayAd<double, 1> od = atm->optical_depth_wrt_rt(wn, s);
      BOOST_CHECK_MATRIX_CLOSE_TOL(od.value(), od_ref[s].value(),
                                   1e-14 * max(abs(od_ref[s].value())));
      BOOST_CHECK_MATRIX_CLOSE_TOL(od.jacobian(), od_ref[s].jacobian(),
                                   1e-14 * max(abs(od_ref[s].jacobian())));
      BOOST_CHECK_CLOSE(atm->column_optical_depth(wn, s, "O2").value(),
                        col_ref[s], 1e-12);
    }
  }
  // The same in AtmosphereLegacy, whose column optical depth cache is
  // used when one is set.
  boost::shared_ptr<AtmosphereLegacy> atm_legacy
    (new AtmosphereLegacy(atm->absorber_ptr(), atm->pressure_ptr(),
                          atm->temperature_ptr(), atm->rayleigh_ptr(),
                          atm->aerosol_ptr(), atm->relative_humidity_ptr(),
                          atm->ground(), atm->altitude_ptr(),
                          atm->constant_ptr()));
  atm_legacy->column_optical_depth_cache() =
    boost::make_shared<ArrayAdMapCache<double, double, 1> >();
  for(int s : {0, 1, 1, 0}) {
    BOOST_TEST_CONTEXT("AtmosphereLegacy, sensor " << s) {
      BOOST_CHECK_CLOSE(atm_legacy->column_optical_depth(wn, s, "O2").value(),
                        col_ref[s], 1e-12);
    }
  }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(atmosphere_standard_jac, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(optical_depth_jac)
{
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  RtAtmosphere& atm = *config_atmosphere;
  IfstreamCs expected_data(test_data_dir() + 
                           "expected/atmosphere_standard/rt_parameters_each_layer");
  Array<double, 1> od_expect, ssa_expect;
  Array<double, 2> scat_momsub_expect;
  expected_data >> scat_momsub_expect;
  expected_data >> od_expect;
  expected_data >> ssa_expect;
  BOOST_CHECK_MATRIX_CLOSE_TOL(
           atm.optical_depth_wrt_state_vector(12929.94, 0).value(), 
           od_expect, 1e-6);
  // Pick an band where we have some CO2, so varying the VMR of CO2 affects 
  // the results.
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(sv.state().copy());
  int spec_index = 2;
  double wn = 4820.0;
  ArrayAd<double, 1> od = 
    atm.optical_depth_wrt_state_vector(wn, spec_index);
  Array<double, 1> od0(od.shape());
  od0 = od.value();
  Array<double, 2> jac = od.jacobian().copy();
  for(int i = 0; i < sv.state().rows(); ++i) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 1> jacfd(od0.shape());
    jacfd = (atm.optical_depth_wrt_rt(wn,spec_index).value() - od0) 
      / epsilon(i);
    if(false) {                        // Can turn this off to dump values,
                                // if needed for debugging
      double diff = max(abs(jac(Range::all(), i) - jacfd));
      if(diff > 0)
        std::cerr << i << ": " << jac(Range::all(), i) << "\n"
                  << jacfd << "\n"
                  << diff << "\n";
    }
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), i), jacfd, 1e-6);
  }
}

BOOST_AUTO_TEST_CASE(ssa_jac)
{
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  RtAtmosphere& atm = *config_atmosphere;
  IfstreamCs expected_data(test_data_dir() + 
                           "expected/atmosphere_standard/rt_parameters_each_layer");
  Array<double, 1> od_expect, ssa_expect;
  Array<double, 2> scat_momsub_expect;
  expected_data >> scat_momsub_expect;
  expected_data >> od_expect;
  expected_data >> ssa_expect;
  BOOST_CHECK_MATRIX_CLOSE_TOL(
    atm.single_scattering_albedo_wrt_state_vector(12929.94, 0).value(), 
    ssa_expect, 1e-6);
  // Pick an band where we have some CO2, so varying the VMR of CO2 affects 
  // the results.
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(sv.state().copy());
  int spec_index = 2;
  double wn = 4820.0;
  ArrayAd<double, 1> ssa = 
    atm.single_scattering_albedo_wrt_state_vector(wn, spec_index);
  Array<double, 1> ssa0(ssa.shape());
  ssa0 = ssa.value();
  Array<double, 2> jac = ssa.jacobian().copy();
  for(int i = 0; i < sv.state().rows(); ++i) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 1> jacfd(ssa0.shape());
    jacfd = (atm.single_scattering_albedo_wrt_rt(wn,spec_index).value() - ssa0) 
      / epsilon(i);
    if(false) {                        // Can turn this off to dump values,
                                // if needed for debugging
      double diff = max(abs(jac(Range::all(), i) - jacfd));
      if(diff > 0)
        std::cerr << i << ": " << jac(Range::all(), i) << "\n"
                  << jacfd << "\n"
                  << diff << "\n";
    }
    // There are a wide range in the size of the difference, because
    // the Jacobian values vary wildly in size from one row to the
    // next. We looked at all the values, and things look
    // reasonable. To have an automated test, we look at having either
    // the difference being very small, or the relative difference
    // small.
    Array<double, 1> diff(jac(Range::all(), i) - jacfd);
    BOOST_CHECK(max(abs(diff)) < 4e-6 || max(abs(where(jacfd == 0, 0, diff / jacfd))) < 5e-4);
  }
}

BOOST_AUTO_TEST_CASE(phase_function_moments_jac)
{
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  RtAtmosphere& atm = *config_atmosphere;
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(sv.state().copy());
  int spec_index = 2;
  double wn = 4820.0;
  ArrayAd<double, 3> sm = 
    atm.phase_function_moments_wrt_state_vector(wn, spec_index);
  Array<double, 3> sm0(sm.shape());
  sm0 = sm.value();
  Array<double, 4> jac = sm.jacobian().copy();
  for(int i = 0; i < sv.state().rows(); ++i) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 3> jacfd(sm.shape());
    jacfd = (atm.phase_function_moments_wrt_rt(wn,spec_index).value() - sm0) 
      / epsilon(i);
    Array<double, 3> diff(jac(Range::all(), Range::all(), Range::all(), i) - 
                          jacfd);
    if(false) {                        // Can turn this off to dump values,
                                // if needed for debugging
      if(max(abs(diff)) > 0) {
        std::cerr << i << ": " << max(abs(diff)) << " " 
                  << max(abs(where(abs(jacfd) < 1e-15, 0, diff / jacfd))) 
                  << "\n";
        std::cerr << jac(Range(0,9), Range::all(), 0, i) << "\n"
                  << jacfd(Range(0,9), Range::all(), 0) << "\n";
      }
    }
  BOOST_CHECK(all(abs(diff) < 4e-6 || abs(where(jacfd == 0, 0, diff / jacfd)) < 1e-4));
  }
}

BOOST_AUTO_TEST_CASE(optical_depth_timing)
{
  REFRACTOR_SKIP_UNLESS(timing_tests_enabled(), timing_test_skip_reason);
  RtAtmosphere& atm = *config_atmosphere;
  int i = 0;
  for(double wn = 12929.94; wn <= 13210.15; wn += 0.01) {
    ArrayAd<double, 1> od = atm.optical_depth_wrt_rt(wn, 0);
    if(++i % 1000 == 0)
      std::cerr << "Done with " << i << "\n"
                << atm.timer_info() << "\n";
  }
}

// Quick versions of the three _jac cases above (plan FT9 step 3): the
// same wavenumber, 4820 cm^-1 of the strong CO2 band, which is a
// wavenumber of the reduced ABSCO tables (test/unit/data/in/absco) as well
// as of the full ones, so both give the same values; the finite difference on
// a few state elements instead of all 47; and snapshots of the value and
// the Jacobian at the fixture's state.
namespace {
// The first state vector element whose name contains each string.
std::vector<int> quick_sv_index(const StateVector& Sv,
                                const std::vector<std::string>& Names)
{
  std::vector<int> res;
  Array<std::string, 1> nm = Sv.state_vector_name();
  for(const auto& n : Names) {
    int found = -1;
    for(int i = 0; i < nm.rows() && found < 0; ++i)
      if(nm(i).find(n) != std::string::npos)
        found = i;
    BOOST_REQUIRE_MESSAGE(found >= 0, "no state vector element named " << n);
    res.push_back(found);
  }
  return res;
}

// A CO2 level, the H2O scaling, the surface pressure, the temperature
// offset and an aerosol extinction: each part of the atmosphere.
const std::vector<std::string> atm_quick_names =
  {"CO2 linear VMR at 541.640 hPa", "H2O Scaling factor", "Surface Pressure",
   "Temperature Offset", "Aerosol kahn_2b gaussian_log Aerosol Ext for Press Lvl 2"};
}

BOOST_AUTO_TEST_CASE(optical_depth_jac_quick)
{
  // Origin: plan FT9 step 3, quick version of optical_depth_jac
  RtAtmosphere& atm = *config_atmosphere;
  IfstreamCs expected_data(test_data_dir() + 
                           "expected/atmosphere_standard/rt_parameters_each_layer");
  Array<double, 1> od_expect, ssa_expect;
  Array<double, 2> scat_momsub_expect;
  expected_data >> scat_momsub_expect;
  expected_data >> od_expect;
  expected_data >> ssa_expect;
  BOOST_CHECK_MATRIX_CLOSE_TOL(
           atm.optical_depth_wrt_state_vector(12929.94, 0).value(), 
           od_expect, 1e-6);
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(sv.state().copy());
  int spec_index = 2;
  double wn = 4820.0;
  ArrayAd<double, 1> od = 
    atm.optical_depth_wrt_state_vector(wn, spec_index);
  check_snapshot_ad("optical_depth", od);
  Array<double, 1> od0(od.value().copy());
  Array<double, 2> jac = od.jacobian().copy();
  for(int i : quick_sv_index(sv, atm_quick_names)) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 1> jacfd(od0.shape());
    jacfd = (atm.optical_depth_wrt_rt(wn,spec_index).value() - od0) 
      / epsilon(i);
    BOOST_CHECK(max(abs(jacfd)) > 0);
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), i), jacfd, 1e-6);
  }
}

BOOST_AUTO_TEST_CASE(ssa_jac_quick)
{
  // Origin: plan FT9 step 3, quick version of ssa_jac
  RtAtmosphere& atm = *config_atmosphere;
  IfstreamCs expected_data(test_data_dir() + 
                           "expected/atmosphere_standard/rt_parameters_each_layer");
  Array<double, 1> od_expect, ssa_expect;
  Array<double, 2> scat_momsub_expect;
  expected_data >> scat_momsub_expect;
  expected_data >> od_expect;
  expected_data >> ssa_expect;
  BOOST_CHECK_MATRIX_CLOSE_TOL(
    atm.single_scattering_albedo_wrt_state_vector(12929.94, 0).value(), 
    ssa_expect, 1e-6);
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(sv.state().copy());
  int spec_index = 2;
  double wn = 4820.0;
  ArrayAd<double, 1> ssa = 
    atm.single_scattering_albedo_wrt_state_vector(wn, spec_index);
  check_snapshot_ad("single_scattering_albedo", ssa);
  Array<double, 1> ssa0(ssa.value().copy());
  Array<double, 2> jac = ssa.jacobian().copy();
  for(int i : quick_sv_index(sv, atm_quick_names)) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 1> jacfd(ssa0.shape());
    jacfd = (atm.single_scattering_albedo_wrt_rt(wn,spec_index).value() - ssa0) 
      / epsilon(i);
    BOOST_CHECK(max(abs(jacfd)) > 0);
    // The long case's test: small absolute or small relative difference
    Array<double, 1> diff(jac(Range::all(), i) - jacfd);
    BOOST_CHECK(max(abs(diff)) < 4e-6 || max(abs(where(jacfd == 0, 0, diff / jacfd))) < 5e-4);
  }
}

BOOST_AUTO_TEST_CASE(phase_function_moments_jac_quick)
{
  // Origin: plan FT9 step 3, quick version of phase_function_moments_jac
  RtAtmosphere& atm = *config_atmosphere;
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(sv.state().copy());
  int spec_index = 2;
  double wn = 4820.0;
  ArrayAd<double, 3> sm = 
    atm.phase_function_moments_wrt_state_vector(wn, spec_index);
  // The scattering moments don't depend on the gases: the surface
  // pressure (the Rayleigh optical depth) and two aerosols in the
  // snapshot, the finite difference on one aerosol only (each
  // calculation of the 1000 moments with their Jacobian takes 2 s in
  // Debug).
  std::vector<int> idx = quick_sv_index(sv, 
    {"Aerosol kahn_2b gaussian_log Aerosol Ext for Press Lvl 2",
     "Surface Pressure", "Aerosol ice gaussian_log Aerosol Ext for Press Lvl 2"});
  // The first 5 of 1000 moments (the whole array is 5 MB of text, with
  // the Jacobian 47 times that), and the Jacobian with respect to the
  // three elements.
  Range r5(0, 4), ra = Range::all();
  REFRACTOR_CHECK_SNAPSHOT("phase_function_moments_value", sm.value()(r5, ra, ra));
  Array<double, 4> jac_sel(5, sm.value().extent(1), sm.value().extent(2),
                           (int) idx.size());
  for(int k = 0; k < (int) idx.size(); ++k)
    jac_sel(ra, ra, ra, k) = sm.jacobian()(r5, ra, ra, idx[k]);
  REFRACTOR_CHECK_SNAPSHOT("phase_function_moments_jacobian", jac_sel);
  Array<double, 3> sm0(sm.value().copy());
  Array<double, 4> jac = sm.jacobian().copy();
  for(int i : {idx[0]}) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 3> jacfd(sm.shape());
    jacfd = (atm.phase_function_moments_wrt_rt(wn,spec_index).value() - sm0) 
      / epsilon(i);
    BOOST_CHECK(max(abs(jacfd)) > 0);
    Array<double, 3> diff(jac(Range::all(), Range::all(), Range::all(), i) - 
                          jacfd);
    BOOST_CHECK(all(abs(diff) < 4e-6 || abs(where(jacfd == 0, 0, diff / jacfd)) < 1e-4));
  }
}

BOOST_AUTO_TEST_SUITE_END()
