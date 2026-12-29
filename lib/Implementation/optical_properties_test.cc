#include "unit_test_support.h"
#include "atmosphere_fixture.h"
#include "optical_properties_wrt_input.h"
#include "optical_properties_wrt_rt.h"
#include "atmosphere_legacy.h"

#include <blitz/array.h>

using namespace FullPhysics;
using namespace blitz;

namespace {
// initialize_with_jacobians is protected
class OpticalPropertiesWrtRtForTest : public OpticalPropertiesWrtRt {
public:
  using OpticalPropertiesWrtRt::initialize_with_jacobians;
  void mark_initialized() { initialized = true; }
};
}
BOOST_FIXTURE_TEST_SUITE(optical_properties, AtmosphereFixture)

BOOST_AUTO_TEST_CASE(sv_basis_jacobian)
{
  double test_wn = 13179.0;
  int test_chan = 0;

  boost::shared_ptr<AtmosphereLegacy> atm_legacy(new AtmosphereLegacy(
      atm->absorber_ptr(), atm->pressure_ptr(), atm->temperature_ptr(),
      atm->rayleigh_ptr(), atm->aerosol_ptr(), atm->relative_humidity_ptr(),
      atm->ground(), atm->altitude_ptr(), atm->constant_ptr()));

  // Check results with jacobian wrt to state vector
  OpticalPropertiesWrtInput opt_prop_wrt_sv = OpticalPropertiesWrtInput();
  opt_prop_wrt_sv.initialize(DoubleWithUnit(test_wn, units::inv_cm), test_chan,
                             atm_legacy->absorber_ptr(),
                             atm_legacy->rayleigh_ptr(),
                             atm_legacy->aerosol_ptr());

  BOOST_CHECK_MATRIX_CLOSE_TOL(
      atm_legacy->optical_depth_wrt_state_vector(test_wn, test_chan).value(),
      opt_prop_wrt_sv.total_optical_depth().value(), 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(
      atm_legacy->optical_depth_wrt_state_vector(test_wn, test_chan).jacobian(),
      opt_prop_wrt_sv.total_optical_depth().jacobian(), 1e-10);

  BOOST_CHECK_MATRIX_CLOSE_TOL(
      atm_legacy->single_scattering_albedo_wrt_state_vector(test_wn, test_chan)
          .value(),
      opt_prop_wrt_sv.total_single_scattering_albedo().value(), 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(
      atm_legacy->single_scattering_albedo_wrt_state_vector(test_wn, test_chan)
          .jacobian(),
      opt_prop_wrt_sv.total_single_scattering_albedo().jacobian(), 1e-10);

  // Aerosol portion of pf
  ArrayAd<double, 2> frac_aer(opt_prop_wrt_sv.aerosol_fraction());
  ArrayAd<double, 3> aer_pf_expt =
      atm_legacy->aerosol_ptr()->pf_mom(test_wn, frac_aer);
  ArrayAd<double, 3> aer_pf_calc =
      opt_prop_wrt_sv.aerosol_phase_function_moments_portion();

  BOOST_CHECK_MATRIX_CLOSE_TOL(aer_pf_expt.value(), aer_pf_calc.value(), 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(aer_pf_expt.jacobian(), aer_pf_calc.jacobian(),
                               1e-10);

  // Total pf which include rayleigh portion which is not exposed by Atmosphere interface
  ArrayAd<double, 3> tot_pf_expt_1 =
      atm_legacy->phase_function_moments_wrt_state_vector(test_wn, test_chan);
  ArrayAd<double, 3> tot_pf_calc_1 =
      opt_prop_wrt_sv.total_phase_function_moments();

  BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_expt_1.value(), tot_pf_calc_1.value(),
                               1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_expt_1.jacobian(),
                               tot_pf_calc_1.jacobian(), 1e-10);

  // Check that phase function can be recomputed with a different number of moments and scattering
  ArrayAd<double, 3> tot_pf_expt_2 =
      atm_legacy->phase_function_moments_wrt_state_vector(test_wn, test_chan,
                                                          200, 1);
  ArrayAd<double, 3> tot_pf_calc_2 =
      opt_prop_wrt_sv.total_phase_function_moments(200, 1);

  BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_expt_2.value(), tot_pf_calc_2.value(),
                               1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_expt_2.jacobian(),
                               tot_pf_calc_2.jacobian(), 1e-10);
}

BOOST_AUTO_TEST_CASE(rt_basis_jacobian)
{
  double test_wn = 13179.0;
  int test_chan = 0;

  boost::shared_ptr<AtmosphereLegacy> atm_legacy =
      boost::make_shared<AtmosphereLegacy>(
          atm->absorber_ptr(), atm->pressure_ptr(), atm->temperature_ptr(),
          atm->rayleigh_ptr(), atm->aerosol_ptr(), atm->relative_humidity_ptr(),
          atm->ground(), atm->altitude_ptr(), atm->constant_ptr());
  statev->add_observer(*atm_legacy);
  // Check results with jacobian wrt to rt inputs
  boost::shared_ptr<OpticalPropertiesWrtRt> opt_prop_wrt_rt =
      boost::make_shared<OpticalPropertiesWrtRt>();
  opt_prop_wrt_rt->initialize(DoubleWithUnit(test_wn, units::inv_cm), test_chan,
                              atm->absorber_ptr(), atm->rayleigh_ptr(),
                              atm->aerosol_ptr());

  BOOST_CHECK_MATRIX_CLOSE_TOL(
      atm_legacy->optical_depth_wrt_rt(test_wn, test_chan).value(),
      opt_prop_wrt_rt->total_optical_depth().value(), 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(
      atm_legacy->optical_depth_wrt_rt(test_wn, test_chan).jacobian(),
      opt_prop_wrt_rt->total_optical_depth().jacobian(), 1e-10);

  BOOST_CHECK_MATRIX_CLOSE_TOL(
      atm_legacy->single_scattering_albedo_wrt_rt(test_wn, test_chan).value(),
      opt_prop_wrt_rt->total_single_scattering_albedo().value(), 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(
      atm_legacy->single_scattering_albedo_wrt_rt(test_wn, test_chan)
          .jacobian(),
      opt_prop_wrt_rt->total_single_scattering_albedo().jacobian(), 1e-10);

  BOOST_CHECK_MATRIX_CLOSE_TOL(
      atm_legacy->intermediate_variable(test_wn, test_chan).jacobian(),
      opt_prop_wrt_rt->intermediate_jacobian(), 1e-10);

  // Aerosol portion of pf
  ArrayAd<double, 2> frac_aer(opt_prop_wrt_rt->aerosol_fraction());
  ArrayAd<double, 3> aer_pf_expt =
      atm_legacy->aerosol_ptr()->pf_mom(test_wn, frac_aer);
  ArrayAd<double, 3> aer_pf_calc =
      opt_prop_wrt_rt->aerosol_phase_function_moments_portion();

  BOOST_CHECK_MATRIX_CLOSE_TOL(aer_pf_expt.value(), aer_pf_calc.value(), 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(aer_pf_expt.jacobian(), aer_pf_calc.jacobian(),
                               1e-10);

  // Total pf which include rayleigh portion which is not exposed by Atmosphere interface
  ArrayAd<double, 3> tot_pf_expt_1 =
      atm_legacy->phase_function_moments_wrt_rt(test_wn, test_chan);
  ArrayAd<double, 3> tot_pf_calc_1 =
      opt_prop_wrt_rt->total_phase_function_moments();

  BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_expt_1.value(), tot_pf_calc_1.value(),
                               1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_expt_1.jacobian(),
                               tot_pf_calc_1.jacobian(), 1e-10);

  // Check that phase function can be recomputed with a different number of moments and scattering
  ArrayAd<double, 3> tot_pf_expt_2 =
      atm_legacy->phase_function_moments_wrt_rt(test_wn, test_chan, 200, 1);
  ArrayAd<double, 3> tot_pf_calc_2 =
      opt_prop_wrt_rt->total_phase_function_moments(200, 1);

  BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_expt_2.value(), tot_pf_calc_2.value(),
                               1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(tot_pf_expt_2.jacobian(),
                               tot_pf_calc_2.jacobian(), 1e-10);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(rt_basis_checks)
{
  const int nlay = 3;
  ArrayAd<double, 1> ray(nlay, 0);
  ray.value() = 0.1;
  ArrayAd<double, 2> gas(nlay, 1, 0), aer_ext(nlay, 1, 0), aer_sca(nlay, 1, 0);
  gas.value() = 0.2;
  aer_ext.value() = 0.3;
  aer_sca.value() = 0.25;
  std::vector<ArrayAd<double, 3>> pf;
  pf.emplace_back(3, nlay, 1, 0);
  pf[0].value() = 1.0;
  boost::shared_ptr<AerosolPhaseFunctionHelper> helper =
      boost::make_shared<AerosolPhaseFunctionPassThruHelper>(pf);
  // Rayleigh with a jacobian of 2 variables and gas with 4: they all
  // have to have the same number
  ArrayAd<double, 1> ray2(nlay, 2);
  ray2.value() = 0.1;
  ray2.jacobian() = 1.0;
  ArrayAd<double, 2> gas4(nlay, 1, 4);
  gas4.value() = 0.2;
  gas4.jacobian() = 1.0;
  OpticalPropertiesWrtRtForTest bad;
  CHECK_THROW_EXCEPTION_CONTAINS(
      bad.initialize_with_jacobians(ray2, gas4, aer_ext, aer_sca, helper),
      "rayleigh_od (2), gas_od(4) and aerosol_ext_od (0)  all need to have the "
      "same size jacobian (4) if they are not constant");
  // Phase function moments that depend on the state are not handled
  std::vector<ArrayAd<double, 3>> pf_jac;
  pf_jac.emplace_back(3, nlay, 1, 2);
  pf_jac[0].value() = 1.0;
  pf_jac[0].jacobian() = 1.0;
  boost::shared_ptr<AerosolPhaseFunctionHelper> helper_jac =
      boost::make_shared<AerosolPhaseFunctionPassThruHelper>(pf_jac);
  OpticalPropertiesWrtRtForTest op;
  op.initialize_with_jacobians(ray, gas, aer_ext, aer_sca, helper_jac);
  op.mark_initialized();
  CHECK_THROW_EXCEPTION_CONTAINS(
      op.aerosol_phase_function_moments_per_particle(),
      "Phase function moments with a jacobian component are not handled at "
      "this time");
}

// Origin: review pass 1, A12
BOOST_AUTO_TEST_CASE(no_gases)
{
  // The gas row of the intermediate Jacobian held what was in memory. Leave
  // something there that isn't zero.
  ArrayAd<double, 1> ray(3, 2);
  ray.value() = 0.1;
  ray.jacobian() = 0.01;
  ArrayAd<double, 2> gas;
  for(int i = 0; i < 20; ++i) {
    {
      std::vector<Array<double, 3>> junk;
      for(int j = 0; j < 20; ++j) {
        junk.emplace_back(3, 2, 2);
        junk.back() = std::numeric_limits<double>::quiet_NaN();
      }
    }
    OpticalPropertiesWrtRt o;
    o.initialize(ray, gas);
    Array<double, 3> j(o.intermediate_jacobian());
    BOOST_REQUIRE_EQUAL(j.depth(), 2);
    BOOST_CHECK(all(j(Range::all(), 0, Range::all()) == 0));
  }
}

BOOST_AUTO_TEST_SUITE_END()
