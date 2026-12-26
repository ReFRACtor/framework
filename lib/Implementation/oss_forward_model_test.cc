#include "oss_forward_model.h"
#include "oss_configuration_fixture.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Origin: plan F0 step 2a. Replaces the TES case (files no machine here
// has): OssForwardModel on the AIRS files of refractor_test_data, from
// framework objects holding the input of the OssMasters tests, compared
// with refractor-muses' MusesOssHandle for the same input without the
// cloud (OssForwardModel has none).

BOOST_FIXTURE_TEST_SUITE(oss_forward_model, OssConfigurationFixture)

// Origin: plan F0 step 2a, bugs 206 and 209. The VMR went to OSS from the top of
// the atmosphere down while pressure and temperature went from the
// surface up, and the Jacobian columns were taken at OSS's level index,
// not framework's (206); with channel domains, spectral_domain gave every
// OSS channel while radiance has the sensor's (209).
BOOST_AUTO_TEST_CASE(radiance)
{
  REFRACTOR_SKIP_UNLESS(have_oss_data, no_oss_data_reason);
  OssForwardModel fm(config_vmr, config_pressure, config_temperature,
                     config_skin_temperature, config_ground, config_obs_zen_ang,
                     config_sol_zen_ang, config_lat, config_surf_alt,
                     config_lambertian, sel_file, od_file, sol_file, fix_file,
                     "NULL", {sensor_domains[0]});
  // Framework's level indexes, top of the atmosphere first
  Array<int, 1> temp_levels(3);
  temp_levels = 0, 10, num_level - 1;
  Array<bool, 1> skin_temp(1);
  skin_temp = true;
  std::vector<Array<int, 1>> gas_levels(gas_names.size());
  gas_levels[0].resize(num_level); // H2O, every level
  gas_levels[0] = tensor::i;
  gas_levels[2].resize(2); // O3
  gas_levels[2] = 20, 30;
  Array<int, 1> emis(1), refl(1);
  emis = 5;
  refl = 10;
  fm.setup_retrieval(boost::make_shared<OssRetrievalFlags>(
      temp_levels, skin_temp, gas_levels, emis, refl));
  fm.setup_grid();
  Array<double, 1> wn = reference->read_field<double, 1>("/clear/wavenumber");
  BOOST_CHECK_MATRIX_CLOSE_TOL(fm.spectral_domain(0).wavenumber(), wn, 1e-3);

  Spectrum rad = fm.radiance(0);
  check_outputs(*fm.cached_outputs, "clear");
  Array<double, 1> y = reference->read_field<double, 1>("/clear/y");
  BOOST_CHECK_MATRIX_CLOSE_TOL(rad.spectral_range().data(), y, 1e-6 * max(y));

  // The Jacobian columns, in the order of the flags: OSS's arrays go
  // from the surface up
  Array<double, 2> jac = rad.spectral_range().data_ad().jacobian();
  BOOST_REQUIRE_EQUAL(jac.cols(), 3 + 1 + num_level + 2 + 1 + 1);
  auto osslev = [&](int i) { return num_level - 1 - i; };
  Array<double, 2> xk_temp = reference->read_field<double, 2>("/clear/xk_temp");
  Array<double, 1> xk_tskin =
      reference->read_field<double, 1>("/clear/xk_tskin");
  Array<double, 3> xk_gas =
      reference->read_field<double, 3>("/clear/xk_out_gas");
  Array<double, 2> xk_em = reference->read_field<double, 2>("/clear/xk_em");
  Array<double, 2> xk_rf = reference->read_field<double, 2>("/clear/xk_rf");
  double tol_t = 1e-6 * max(abs(xk_temp));
  double tol_g = 1e-6 * max(abs(xk_gas));
  int c = 0;
  for(int l : {0, 10, num_level - 1})
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), c++),
                                 xk_temp(Range::all(), osslev(l)), tol_t);
  BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), c++), xk_tskin,
                               1e-6 * max(abs(xk_tskin)));
  for(int l = 0; l < num_level; ++l)
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), c++),
                                 xk_gas(0, Range::all(), osslev(l)), tol_g);
  for(int l : {20, 30})
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), c++),
                                 xk_gas(1, Range::all(), osslev(l)), tol_g);
  BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), c++), xk_em(Range::all(), 5),
                               1e-6 * max(abs(xk_em)));
  BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), c++), xk_rf(Range::all(), 10),
                               1e-12);
}

BOOST_AUTO_TEST_SUITE_END()
