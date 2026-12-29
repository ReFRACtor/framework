#include "oss_interface.h"
#include "oss_configuration_fixture.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Origin: plan F0 step 2a. These replace the TES cases (the
// aura-tes-B1B2 and B2B11B22A1 files and tape5_nc4.nc, which no machine
// here has): OssMasters on the AIRS files of refractor_test_data,
// compared with refractor-muses' MusesOssHandle for the same input.

BOOST_FIXTURE_TEST_SUITE(oss_interface, OssConfigurationFixture)

// Origin: plan F0 step 2a, bug 204. Must be the suite's first case: the
// bug is in the first cppinitwrapper call of a process (MUSESCI-1240),
// and each suite runs in its own process.
BOOST_AUTO_TEST_CASE(matches_refractor_muses)
{
  REFRACTOR_SKIP_UNLESS(have_oss_data, no_oss_data_reason);
  OssMasters oss(fixed_inputs(gas_names, modified_inputs->surf_grid.rows(),
                              sensor_domains));
  oss.init();
  Array<double, 1> freq_oss = reference->read_field<double, 1>("/freq_oss");
  BOOST_CHECK_EQUAL(oss.fixed_outputs->num_chan, freq_oss.rows());
  BOOST_CHECK_MATRIX_CLOSE_TOL(oss.fixed_outputs->full_spectral_point.value,
                               freq_oss, 1e-3);
  for(int s = 0; s < 2; ++s) {
    BOOST_TEST_CONTEXT("sensor " << s)
    {
      check_outputs(*oss.run_fwd_model(s, modified_inputs),
                    "sensor_" + std::to_string(s));
    }
  }
}

// Origin: plan F0 step 2a, bug 205. The Fortran sizes the emissivity and
// reflectivity Jacobians by the surface grid it is given, not by the
// number of surface points of the initialization.
BOOST_AUTO_TEST_CASE(surface_grid_size)
{
  REFRACTOR_SKIP_UNLESS(have_oss_data, no_oss_data_reason);
  int nsurf = modified_inputs->surf_grid.rows();
  OssMasters oss(fixed_inputs(gas_names, nsurf + 10, sensor_domains));
  oss.init();
  auto out = oss.run_fwd_model(0, modified_inputs);
  BOOST_CHECK_EQUAL(out->xk_em.value.cols(), nsurf);
  BOOST_CHECK_EQUAL(out->xk_rf.value.cols(), nsurf);
  check_outputs(*out, "sensor_0");
}

// Origin: plan F0 step 2a. refractor-muses pads each gas name to 6
// characters (liboss's lenMol), framework to the longest name: OSS
// trims the names, so either gives the same result.
BOOST_AUTO_TEST_CASE(gas_name_padding)
{
  REFRACTOR_SKIP_UNLESS(have_oss_data, no_oss_data_reason);
  std::vector<std::string> padded;
  for(auto g : gas_names) {
    g.resize(6, ' ');
    padded.push_back(g);
  }
  auto fi =
      fixed_inputs(padded, modified_inputs->surf_grid.rows(), sensor_domains);
  BOOST_CHECK_EQUAL(fi->oss_gas_names->substrlen, 6);
  BOOST_CHECK_EQUAL(
      fixed_inputs(gas_names, 1, sensor_domains)->oss_gas_names->substrlen, 3);
  OssMasters oss(fi);
  oss.init();
  check_outputs(*oss.run_fwd_model(1, modified_inputs), "sensor_1");
}

// Origin: plan F0 step 2a. A second OssMasters replaces the first's
// initialization (liboss has one global state).
BOOST_AUTO_TEST_CASE(reinitialize)
{
  REFRACTOR_SKIP_UNLESS(have_oss_data, no_oss_data_reason);
  {
    OssMasters oss(fixed_inputs(gas_names, modified_inputs->surf_grid.rows(),
                                {sensor_domains[1]}));
    oss.init();
  }
  OssMasters oss(fixed_inputs(gas_names, modified_inputs->surf_grid.rows(),
                              sensor_domains));
  oss.init();
  check_outputs(*oss.run_fwd_model(0, modified_inputs), "sensor_0");
}

// Origin: plan F0 step 2a, bug 205 (its siblings). The Fortran takes
// each input array's size from the counts it is given, so an array of
// another size is refused before the call.
BOOST_AUTO_TEST_CASE(input_sizes_checked)
{
  REFRACTOR_SKIP_UNLESS(have_oss_data, no_oss_data_reason);
  OssMasters oss(fixed_inputs(gas_names, modified_inputs->surf_grid.rows(),
                              sensor_domains));
  oss.init();
  const OssModifiedInputs& m = *modified_inputs;
  Array<float, 1> short_p(m.pressure.value(Range(0, num_level - 2)).copy());
  Array<float, 1> temp(m.temp.value.copy()), emis(m.emis.value.copy());
  Array<float, 1> refl(m.refl.value.copy()), ext(m.ext_cld.value.copy());
  Array<float, 1> sg(m.surf_grid.value.copy()), cg(m.cld_grid.value.copy());
  Array<float, 1> short_emis(emis(Range(1, toEnd)).copy());
  Array<float, 2> vmr(m.vmr_gas.value.copy());
  auto inputs = [&](Array<float, 1>& P, Array<float, 1>& E) {
    return boost::make_shared<OssModifiedInputs>(
        P, temp, m.skin_temp.value, vmr, E, refl, m.scale_cld.value,
        m.pressure_cld.value, ext, sg, cg, m.obs_zen_ang.value,
        m.sol_zen_ang.value, m.lat.value, m.surf_alt.value, m.lambertian);
  };
  Array<float, 1> p(m.pressure.value.copy());
  BOOST_CHECK_THROW(oss.run_fwd_model(0, inputs(short_p, emis)), Exception);
  BOOST_CHECK_THROW(oss.run_fwd_model(0, inputs(p, short_emis)), Exception);
  check_outputs(*oss.run_fwd_model(0, inputs(p, emis)), "sensor_0");
}

// OSS has one state in a process. The first of two objects computed with
// the second's channels, and its destructor released the second's state.
// Origin: review pass 1, I23
BOOST_AUTO_TEST_CASE(state_of_another_object)
{
  REFRACTOR_SKIP_UNLESS(have_oss_data, no_oss_data_reason);
  const int nsurf = modified_inputs->surf_grid.rows();
  auto first = boost::make_shared<OssMasters>(
      fixed_inputs(gas_names, nsurf, {sensor_domains[1]}));
  CHECK_THROW_EXCEPTION_CONTAINS(first->run_fwd_model(0, modified_inputs),
                                 "init was not called");
  first->init();
  OssMasters second(fixed_inputs(gas_names, nsurf, sensor_domains));
  second.init();
  CHECK_THROW_EXCEPTION_CONTAINS(first->run_fwd_model(0, modified_inputs),
                                 "another OssMasters was initialized");
  first.reset();
  check_outputs(*second.run_fwd_model(0, modified_inputs), "sensor_0");
}

BOOST_AUTO_TEST_SUITE_END()
