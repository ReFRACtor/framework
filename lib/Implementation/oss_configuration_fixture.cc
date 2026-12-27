#include "oss_configuration_fixture.h"
#include "unit_test_support.h"
#include "absorber_vmr_level.h"
#include "surface_temperature_direct.h"
#include "temperature_level.h"
#include "pressure_sigma.h"
#include "ground_emissivity_piecewise.h"
#include <boost/filesystem.hpp>

using namespace FullPhysics;
using namespace blitz;

const char* OssConfigurationFixture::no_oss_data_reason =
    "the AIRS OSS files of refractor_test_data/OSP/OSS_FM are not in "
    "oss_data_dir (OSS_DATA_DIR)";

namespace {
Array<double, 1> reversed(const Array<float, 1>& A)
{
  Array<double, 1> res(A.rows());
  for(int i = 0; i < A.rows(); ++i)
    res(i) = A(A.rows() - 1 - i);
  return res;
}
}

OssConfigurationFixture::OssConfigurationFixture()
{
  std::string dir = oss_data_dir() + "AIRS/2017-07/";
  sel_file = dir + "aqua-airs-B1B2B3-unapod-loc-clear-23V-M12.4-v1.0.train.sel";
  od_file = dir + "aqua-airs-B1B2B3-unapod-loc-clear-23V-M12.4-v1.0.train.lut";
  sol_file = dir + "newkur.dat";
  fix_file = dir + "default.dat";
  have_oss_data =
      boost::filesystem::exists(sel_file) && boost::filesystem::exists(od_file);
  // As script/make_oss_reference.py's GASES and JACOBIAN_GASES
  gas_names = {"H2O", "CO2", "O3", "N2O", "CO", "CH4"};
  gas_jacobian_names = {"H2O", "O3"};

  HdfFile in(test_data_dir() + "in/oss/oss_airs_input.h5");
  reference = boost::make_shared<HdfFile>(
      test_data_dir() + "expected/oss_interface/oss_airs_reference.h5");
  Array<float, 1> pressure = in.read_field<float, 1>("/pressure");
  Array<float, 1> temperature = in.read_field<float, 1>("/temperature");
  Array<float, 2> vmr_gas = in.read_field<float, 2>("/vmr_gas");
  Array<float, 1> surf_grid = in.read_field<float, 1>("/surface_grid");
  Array<float, 1> emis = in.read_field<float, 1>("/emissivity");
  Array<float, 1> refl(1.0f - emis);
  Array<float, 1> cld_grid = in.read_field<float, 1>("/cloud_grid");
  Array<float, 1> ext_cld = in.read_field<float, 1>("/cloud_extinction");
  float skin_temp = in.read_field<float>("/skin_temperature");
  float obs_zen = in.read_field<float>("/observation_zenith");
  float sol_zen = in.read_field<float>("/solar_zenith");
  float lat = in.read_field<float>("/latitude");
  float surf_alt = in.read_field<float>("/surface_altitude");
  bool lambertian = in.read_field<int>("/lambertian") != 0;
  min_extinction_cloud = in.read_field<float>("/min_extinction_cloud");
  num_level = pressure.rows();
  modified_inputs = boost::make_shared<OssModifiedInputs>(
      pressure, temperature, skin_temp, vmr_gas, emis, refl,
      in.read_field<float>("/scale_cloud"),
      in.read_field<float>("/pressure_cloud"), ext_cld, surf_grid, cld_grid,
      obs_zen, sol_zen, lat, surf_alt, lambertian);

  for(int s = 0; s < 2; ++s) {
    Array<double, 1> wn = reference->read_field<double, 1>(
        "/sensor_" + std::to_string(s) + "/wavenumber");
    sensor_domains.push_back(
        boost::make_shared<SpectralDomain>(wn, units::inv_cm));
  }

  // Framework's objects: levels from the top of the atmosphere down
  Array<double, 1> press_pa(reversed(pressure) * 100.0);
  config_pressure = boost::make_shared<PressureSigma>(
      press_pa, press_pa(press_pa.rows() - 1));
  config_temperature = boost::make_shared<TemperatureLevel>(
      reversed(temperature), config_pressure);
  for(int g = 0; g < static_cast<int>(gas_names.size()); ++g) {
    Array<float, 1> v(vmr_gas(g, Range::all()));
    config_vmr.push_back(boost::make_shared<AbsorberVmrLevel>(
        config_pressure, reversed(v), gas_names[static_cast<std::size_t>(g)]));
  }
  Array<double, 1> st(1);
  st = skin_temp;
  config_skin_temperature = boost::make_shared<SurfaceTemperatureDirect>(
      ArrayWithUnit<double, 1>(st, units::K));
  Array<double, 1> sg(cast<double>(surf_grid));
  config_ground = boost::make_shared<GroundEmissivityPiecewise>(
      ArrayWithUnit<double, 1>(sg, units::inv_cm),
      Array<double, 1>(cast<double>(emis)));
  config_obs_zen_ang = DoubleWithUnit(obs_zen, units::deg);
  config_sol_zen_ang = DoubleWithUnit(sol_zen, units::deg);
  config_lat = DoubleWithUnit(lat, units::deg);
  config_surf_alt = DoubleWithUnit(surf_alt, units::m);
  config_lambertian = lambertian;
}

//-----------------------------------------------------------------------
/// The fixed inputs of the reference, with the given gas names, number
/// of surface points and channels.
//-----------------------------------------------------------------------

boost::shared_ptr<OssFixedInputs> OssConfigurationFixture::fixed_inputs(
    const std::vector<std::string>& Gas_names, int Num_surf_points,
    const std::vector<boost::shared_ptr<SpectralDomain>>& Channel_domains) const
{
  std::vector<std::string> g(Gas_names);
  std::vector<std::string> gj(gas_jacobian_names);
  std::string sel(sel_file), od(od_file), sol(sol_file), fix(fix_file);
  std::string ch_sel("NULL");
  return boost::make_shared<OssFixedInputs>(
      g, gj, sel, od, sol, fix, ch_sel, num_level, Num_surf_points,
      min_extinction_cloud, Channel_domains);
}

//-----------------------------------------------------------------------
/// Compare each output with the reference's group (sensor_0, sensor_1 or
/// clear). The reference comes from the same liboss.so and the same
/// float inputs, so the outputs agree to float round off; the
/// tolerance is relative to each array's largest value. (A process
/// whose first cppinitwrapper call isn't repeated differs by 1e-5 in
/// the radiance and 1e-2 in the cloud pressure Jacobian, MUSESCI-1240.)
//-----------------------------------------------------------------------

void OssConfigurationFixture::check_outputs(const OssModifiedOutputs& Out,
                                            const std::string& Group) const
{
  auto tol = [](const auto& A) { return std::max(1e-6 * max(abs(A)), 1e-15); };
  std::string g = "/" + Group + "/";
  Array<double, 1> y = reference->read_field<double, 1>(g + "y");
  BOOST_CHECK_MATRIX_CLOSE_TOL(Out.y.value, y, tol(y));
  Array<double, 2> xk_temp = reference->read_field<double, 2>(g + "xk_temp");
  BOOST_CHECK_MATRIX_CLOSE_TOL(Out.xk_temp.value, xk_temp, tol(xk_temp));
  Array<double, 1> xk_tskin = reference->read_field<double, 1>(g + "xk_tskin");
  BOOST_CHECK_MATRIX_CLOSE_TOL(Out.xk_tskin.value, xk_tskin, tol(xk_tskin));
  Array<double, 3> xk_out_gas =
      reference->read_field<double, 3>(g + "xk_out_gas");
  BOOST_CHECK_MATRIX_CLOSE_TOL(Out.xk_out_gas.value, xk_out_gas,
                               tol(xk_out_gas));
  Array<double, 2> xk_em = reference->read_field<double, 2>(g + "xk_em");
  BOOST_CHECK_MATRIX_CLOSE_TOL(Out.xk_em.value, xk_em, tol(xk_em));
  Array<double, 2> xk_rf = reference->read_field<double, 2>(g + "xk_rf");
  BOOST_CHECK_MATRIX_CLOSE_TOL(Out.xk_rf.value, xk_rf, tol(xk_rf));
  Array<double, 1> xk_cldln_pres =
      reference->read_field<double, 1>(g + "xk_cldln_pres");
  BOOST_CHECK_MATRIX_CLOSE_TOL(Out.xk_cldln_pres.value, xk_cldln_pres,
                               tol(xk_cldln_pres));
  Array<double, 2> xk_cldln_ext =
      reference->read_field<double, 2>(g + "xk_cldln_ext");
  BOOST_CHECK_MATRIX_CLOSE_TOL(Out.xk_cldln_ext.value, xk_cldln_ext,
                               tol(xk_cldln_ext));
}
