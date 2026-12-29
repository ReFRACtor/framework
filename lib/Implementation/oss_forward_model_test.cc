#include "oss_forward_model.h"
#include "oss_configuration_fixture.h"
#include "absorber_vmr_level.h"
#include "ground_lambertian_piecewise.h"
#include "state_mapping_log.h"
#include "state_vector.h"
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
  // The columns are by the VMR, the emissivity (with the reflectivity 1 -
  // emissivity) and the reflectivity
  Array<double, 2> vmr(2, num_level);
  int g = 0;
  for(int gas : {0, 2})
    vmr(g++, Range::all()) =
        config_vmr[static_cast<std::size_t>(gas)]
            ->vmr_grid(*config_pressure, Pressure::INCREASING_PRESSURE)
            .value();
  int c = 0;
  for(int l : {0, 10, num_level - 1})
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), c++),
                                 xk_temp(Range::all(), osslev(l)), tol_t);
  BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), c++), xk_tskin,
                               1e-6 * max(abs(xk_tskin)));
  auto check_gas = [&](int gas, int l) {
    Array<double, 1> e(xk_gas(gas, Range::all(), osslev(l)) / vmr(gas, l));
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), c++), e,
                                 1e-6 * max(abs(xk_gas)) / vmr(gas, l));
  };
  for(int l = 0; l < num_level; ++l)
    check_gas(0, l);
  for(int l : {20, 30})
    check_gas(1, l);
  double tol_e = 1e-6 * max(abs(xk_em));
  Array<double, 1> e_emis(xk_em(Range::all(), 5) - xk_rf(Range::all(), 5));
  BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), c++), e_emis, tol_e);
  Array<double, 1> e_refl(xk_rf(Range::all(), 10) - xk_em(Range::all(), 10));
  BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), c++), e_refl, tol_e);
}

// With the objects attached to a state vector the Jacobian is by the state
// vector, whatever the mapping: against finite differences, with the VMR
// linear and logarithmic, and the ground an emissivity and a reflectivity.
// Origin: bug 211 (F0 step 2a; handoff question 40)
BOOST_AUTO_TEST_CASE(jacobian_by_the_state_vector)
{
  REFRACTOR_SKIP_UNLESS(have_oss_data, no_oss_data_reason);
  Range ra = Range::all();
  Array<double, 1> temp(
      config_temperature
          ->temperature_grid(*config_pressure, Pressure::INCREASING_PRESSURE)
          .value.value());
  for(std::size_t g : {std::size_t(0), std::size_t(2)}) {
    Array<double, 1> gas_vmr(
        config_vmr[g]
            ->vmr_grid(*config_pressure, Pressure::INCREASING_PRESSURE)
            .value());
    ArrayWithUnit<double, 1> points(config_ground->spectral_points());
    int num_point = points.rows();
    Array<double, 1> emis(num_point);
    for(int i = 0; i < num_point; ++i)
      emis(i) =
          config_ground
              ->surface_parameter(points.convert(units::inv_cm).value(i), 0)
              .value()(0);
    for(bool log_vmr : {false, true}) {
      bool reflectivity = log_vmr;
      BOOST_TEST_CONTEXT(gas_names[g] << (log_vmr ? ", log VMR, reflectivity"
                                                  : ", linear VMR, emissivity"))
      {
        boost::shared_ptr<StateMapping> mapping;
        if(log_vmr)
          mapping = boost::make_shared<StateMappingLog>();
        else
          mapping = boost::make_shared<StateMappingLinear>();
        std::vector<boost::shared_ptr<AbsorberVmr>> vmr(config_vmr);
        vmr[g] = boost::make_shared<AbsorberVmrLevel>(config_pressure, gas_vmr,
                                                      gas_names[g], mapping);
        boost::shared_ptr<GroundPiecewise> ground(config_ground);
        if(reflectivity)
          ground = boost::make_shared<GroundLambertianPiecewise>(
              points, Array<double, 1>(1.0 - emis));
        OssForwardModel fm(vmr, config_pressure, config_temperature,
                           config_skin_temperature, ground, config_obs_zen_ang,
                           config_sol_zen_ang, config_lat, config_surf_alt,
                           config_lambertian, sel_file, od_file, sol_file,
                           fix_file, "NULL", {sensor_domains[0]});
        Array<int, 1> levels(num_level), all_points(num_point), none(0);
        levels = tensor::i;
        all_points = tensor::i;
        Array<bool, 1> skin_temp(1);
        skin_temp = true;
        std::vector<Array<int, 1>> gas_levels(gas_names.size());
        gas_levels[g].reference(levels);
        fm.setup_retrieval(boost::make_shared<OssRetrievalFlags>(
            levels, skin_temp, gas_levels, reflectivity ? none : all_points,
            reflectivity ? all_points : none));
        fm.setup_grid();

        StateVector sv;
        sv.add_observer(*config_temperature);
        sv.add_observer(*config_skin_temperature);
        sv.add_observer(*vmr[g]);
        sv.add_observer(*ground);
        const int first_vmr = num_level + 1, first_ground = 2 * num_level + 1;
        Array<double, 1> x(first_ground + num_point);
        x(Range(0, num_level - 1)) = temp;
        x(num_level) =
            config_skin_temperature->surface_temperature(0).value.value();
        x(Range(first_vmr, first_vmr + num_level - 1)) =
            log_vmr ? Array<double, 1>(log(gas_vmr)) : gas_vmr;
        x(Range(first_ground, first_ground + num_point - 1)) =
            reflectivity ? Array<double, 1>(1.0 - emis) : emis;
        sv.update_state(x);
        Array<double, 2> jac(
            fm.radiance(0).spectral_range().data_ad().jacobian().copy());
        BOOST_REQUIRE_EQUAL(jac.cols(), x.rows());

        auto check = [&](const std::string& what, int col, double dx,
                         double tol = 0.02) {
          Array<double, 1> xp(x.copy()), xm(x.copy());
          xp(col) += dx;
          xm(col) -= dx;
          sv.update_state(xp);
          Array<double, 1> yp(fm.radiance(0).spectral_range().data().copy());
          sv.update_state(xm);
          Array<double, 1> ym(fm.radiance(0).spectral_range().data().copy());
          sv.update_state(x);
          Array<double, 1> fd((yp - ym) / (2 * dx));
          double scale = max(abs(fd));
          // OSS works in single precision
          double noise = 4e-7 * max(abs(yp)) / dx;
          BOOST_TEST_MESSAGE(what << " column " << col << ": largest " << scale
                                  << ", difference "
                                  << max(abs(jac(ra, col) - fd)) << ", noise "
                                  << noise);
          BOOST_CHECK_GT(scale, 5 * noise);
          BOOST_CHECK_MATRIX_CLOSE_TOL(jac(ra, col), fd, tol * scale + noise);
        };
        // The strongest column of each part
        auto strongest = [&](int first, int n) {
          int best = first;
          for(int i = first; i < first + n; ++i)
            if(max(abs(jac(ra, i))) > max(abs(jac(ra, best))))
              best = i;
          return best;
        };
        check("temperature", strongest(0, num_level), 0.5);
        check("skin temperature", num_level, 0.5);
        // OSS's own derivative by H2O differs from its radiance's by up to 4%
        // at a few channels; by O3 it doesn't
        const double tol_gas = (g == 0 ? 0.05 : 0.02);
        int iv = strongest(first_vmr, num_level);
        check("VMR", iv, log_vmr ? 0.02 : 0.02 * x(iv), tol_gas);
        iv = first_vmr + num_level - 8; // a lower level, with a larger VMR
        check("VMR", iv, log_vmr ? 0.02 : 0.02 * x(iv), tol_gas);
        check("ground", strongest(first_ground, num_point), 0.02);
        sv.remove_observer(*config_temperature);
        sv.remove_observer(*config_skin_temperature);
        sv.remove_observer(*ground);
      }
    }
  }
}

// A state vector with other elements than the flags
BOOST_AUTO_TEST_CASE(state_vector_that_does_not_fit)
{
  REFRACTOR_SKIP_UNLESS(have_oss_data, no_oss_data_reason);
  OssForwardModel fm(config_vmr, config_pressure, config_temperature,
                     config_skin_temperature, config_ground, config_obs_zen_ang,
                     config_sol_zen_ang, config_lat, config_surf_alt,
                     config_lambertian, sel_file, od_file, sol_file, fix_file,
                     "NULL", {sensor_domains[0]});
  Array<int, 1> temp_levels(2), none(0);
  temp_levels = 0, 1;
  Array<bool, 1> skin_temp(1);
  skin_temp = false;
  fm.setup_retrieval(boost::make_shared<OssRetrievalFlags>(
      temp_levels, skin_temp, std::vector<Array<int, 1>>(gas_names.size()),
      none, none));
  fm.setup_grid();
  StateVector sv;
  sv.add_observer(*config_temperature);
  Array<double, 1> temp(
      config_temperature
          ->temperature_grid(*config_pressure, Pressure::INCREASING_PRESSURE)
          .value.value()
          .copy());
  sv.update_state(temp);
  CHECK_THROW_EXCEPTION_CONTAINS(fm.radiance(0),
                                 "the state vector of the temperature has " +
                                     std::to_string(num_level) +
                                     " elements, the retrieval flags give 2");
}

// A state vector with the elements in another order than the flags gave
// columns of zeros without a word
// Origin: review pass 1, I23
BOOST_AUTO_TEST_CASE(state_vector_in_another_order)
{
  REFRACTOR_SKIP_UNLESS(have_oss_data, no_oss_data_reason);
  OssForwardModel fm(config_vmr, config_pressure, config_temperature,
                     config_skin_temperature, config_ground, config_obs_zen_ang,
                     config_sol_zen_ang, config_lat, config_surf_alt,
                     config_lambertian, sel_file, od_file, sol_file, fix_file,
                     "NULL", {sensor_domains[0]});
  Array<int, 1> levels(num_level), none(0);
  levels = tensor::i;
  Array<bool, 1> skin_temp(1);
  skin_temp = true;
  fm.setup_retrieval(boost::make_shared<OssRetrievalFlags>(
      levels, skin_temp, std::vector<Array<int, 1>>(gas_names.size()), none,
      none));
  fm.setup_grid();
  Array<double, 1> temp(
      config_temperature
          ->temperature_grid(*config_pressure, Pressure::INCREASING_PRESSURE)
          .value.value()
          .copy());
  // The flags have the temperature first
  Array<double, 1> x(num_level + 1);
  x(0) = config_skin_temperature->surface_temperature(0).value.value();
  x(Range(1, num_level)) = temp;
  StateVector sv;
  sv.add_observer(*config_skin_temperature);
  sv.add_observer(*config_temperature);
  sv.update_state(x);
  CHECK_THROW_EXCEPTION_CONTAINS(fm.radiance(0),
                                 "must have the order of the flags");
  sv.remove_observer(*config_skin_temperature);
  sv.remove_observer(*config_temperature);
}

BOOST_AUTO_TEST_SUITE_END()
