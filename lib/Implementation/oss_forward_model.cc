#include "oss_forward_model.h"
#include "ground_lambertian_piecewise.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
//-----------------------------------------------------------------------
/// The Jacobian columns of one retrieved quantity (a profile, the skin
/// temperature or the emissivity), starting at column First_col of Jac.
///
/// Dy_dq is the radiance's derivative by the quantity, channel x
/// element. With Q attached to a state vector its Jacobian gives the
/// columns, whatever mapping or interpolation lies between. Without,
/// the columns are the derivatives by the elements Index themselves.
///
/// Quantity_first_col and Quantity_num_col give the columns that belong to
/// Q, which are more than Index's for the emissivity and reflectivity.
//-----------------------------------------------------------------------

void fill_jacobian(const Array<double, 2>& Dy_dq, const ArrayAd<double, 1>& Q,
                   const Array<int, 1>& Index, int First_col,
                   const std::string& Name, Array<double, 2>& Jac,
                   int Quantity_first_col, int Quantity_num_col)
{
  if(!Q.is_constant() && Q.number_variable() != Jac.cols()) {
    Exception e;
    e << "OssForwardModel: the state vector of " << Name << " has "
      << Q.number_variable() << " elements, the retrieval flags give "
      << Jac.cols();
    throw e;
  }
  if(!Q.is_constant())
    // The columns are the elements in the order of the retrieval flags. A
    // state vector in another order would give columns of zeros.
    for(int col = 0; col < Q.number_variable(); ++col) {
      if(col >= Quantity_first_col &&
         col < Quantity_first_col + Quantity_num_col)
        continue;
      if(any(Q.jacobian()(Range::all(), col) != 0)) {
        Exception e;
        e << "OssForwardModel: " << Name << " depends on element " << col
          << " of the state vector, but the retrieval flags give it the "
          << Quantity_num_col << " elements from " << Quantity_first_col
          << " on. The state vector must have the order of the flags.";
        throw e;
      }
    }
  for(int i = 0; i < Index.rows(); ++i) {
    int col = First_col + i;
    if(Q.is_constant()) {
      range_check(Index(i), 0, Dy_dq.cols());
      Jac(Range::all(), col) = Dy_dq(Range::all(), Index(i));
      continue;
    }
    Jac(Range::all(), col) = 0;
    for(int j = 0; j < Dy_dq.cols(); ++j) {
      double dq_dx = Q.jacobian()(j, col);
      if(dq_dx != 0)
        Jac(Range::all(), col) += Dy_dq(Range::all(), j) * dq_dx;
    }
  }
}
}

OssForwardModel::OssForwardModel(
    const std::vector<boost::shared_ptr<AbsorberVmr>>& Vmr,
    const boost::shared_ptr<Pressure>& Pressure_,
    const boost::shared_ptr<Temperature>& Temperature_,
    const boost::shared_ptr<SurfaceTemperature>& Skin_temperature,
    const boost::shared_ptr<GroundPiecewise>& Ground_,
    DoubleWithUnit Obs_zen_ang, DoubleWithUnit Sol_zen_ang, DoubleWithUnit Lat,
    DoubleWithUnit Surf_alt, bool Lambertian, const std::string& Sel_file,
    const std::string& Od_file, const std::string& Sol_file,
    const std::string& Fix_file, const std::string& Ch_sel_file,
    std::vector<boost::shared_ptr<SpectralDomain>> Channel_domains,
    int Max_chans)
  : vmr(Vmr), pressure(Pressure_), temperature(Temperature_),
    skin_temperature(Skin_temperature), ground(Ground_),
    obs_zen_ang(Obs_zen_ang), sol_zen_ang(Sol_zen_ang), lat(Lat),
    surf_alt(Surf_alt), lambertian(Lambertian), sel_file(Sel_file),
    sel_file_sz(static_cast<int>(Sel_file.length())), od_file(Od_file),
    od_file_sz(static_cast<int>(Od_file.length())), sol_file(Sol_file),
    sol_file_sz(static_cast<int>(Sol_file.length())), fix_file(Fix_file),
    fix_file_sz(static_cast<int>(Fix_file.length())), ch_sel_file(Ch_sel_file),
    ch_sel_file_sz(static_cast<int>(Ch_sel_file.length())),
    max_chans(Max_chans), channel_domains(Channel_domains), is_setup(false)
{
}

void OssForwardModel::setup_grid()
{

  std::vector<std::string> gas_names;
  std::vector<std::string> gas_jacobian_names;

  for(std::size_t gas_index = 0; gas_index < vmr.size(); gas_index++) {
    gas_names.push_back(vmr[gas_index]->gas_name());
    if(retrieval_flags && retrieval_flags->gas_levels()[gas_index].rows()) {
      gas_jacobian_names.push_back(vmr[gas_index]->gas_name());
    }
  }

  int num_vert_lev = pressure->number_level();
  int num_surf_points = ground->spectral_points().value.rows();

  /* TODO: Clouds disabled */
  float min_extinct_cld = 999.0;

  fixed_inputs = boost::make_shared<OssFixedInputs>(
      gas_names, gas_jacobian_names, sel_file, od_file, sol_file, fix_file,
      ch_sel_file, num_vert_lev, num_surf_points, min_extinct_cld,
      channel_domains, max_chans);
  oss_master = boost::make_shared<OssMasters>(fixed_inputs);
  oss_master->init();
  center_spectral_point.units =
      oss_master->fixed_outputs->full_spectral_point.units;
  center_spectral_point.value.resize(
      oss_master->fixed_outputs->full_spectral_point.value.rows());
  center_spectral_point.value =
      cast<double>(oss_master->fixed_outputs->full_spectral_point.value);
  is_setup = true;
}

SpectralDomain OssForwardModel::spectral_domain(int Sensor_index) const
{
  range_check(Sensor_index, 0, num_channels());
  if(!is_setup || channel_domains.empty())
    return SpectralDomain(center_spectral_point);
  // The channels of this sensor, which are what radiance returns
  const ArrayWithUnit<float, 1>& p =
      oss_master->fixed_outputs
          ->sensor_spectral_point[static_cast<std::size_t>(Sensor_index)];
  Array<double, 1> wn(cast<double>(p.value));
  return SpectralDomain(ArrayWithUnit<double, 1>(wn, p.units));
}

Spectrum OssForwardModel::radiance(int sensor_index,
                                   [[maybe_unused]] bool skip_jacobian) const
{
  if(!is_setup) {
    throw Exception(
        "Call setup_grid() to initialize before asking for radiances.");
  }
  // OSS takes its profiles from the surface up; the Jacobians it returns
  // are in that order too (oss_levels below).
  ArrayAdWithUnit<double, 1> pressure_grid =
      pressure->pressure_grid(Pressure::DECREASING_PRESSURE)
          .convert(units::mbar);
  Array<float, 1> oss_pressure(cast<float>(pressure_grid.value.value()));

  ArrayAdWithUnit<double, 1> temperature_grid =
      temperature->temperature_grid(*pressure, Pressure::DECREASING_PRESSURE)
          .convert(units::K);
  Array<float, 1> oss_temperature(cast<float>(temperature_grid.value.value()));

  AutoDerivative<double> skin_temp =
      skin_temperature->surface_temperature(sensor_index)
          .convert(units::K)
          .value;
  float oss_skin_temp = static_cast<float>(skin_temp.value());

  Array<float, 2> vmr_gas(static_cast<int>(vmr.size()),
                          pressure->number_level());
  std::vector<ArrayAd<double, 1>> vmr_grid;
  for(std::size_t gas_index = 0; gas_index < vmr.size(); gas_index++) {
    vmr_grid.push_back(
        vmr[gas_index]->vmr_grid(*pressure, Pressure::DECREASING_PRESSURE));
    vmr_gas(static_cast<int>(gas_index), Range::all()) =
        cast<float>(vmr_grid[gas_index].value());
  }

  ArrayWithUnit<double, 1> surface_grid =
      ground->spectral_points().convert(units::inv_cm);
  Array<float, 1> oss_surface_grid(
      cast<float>(surface_grid.value(Range::all())));
  // The parameter of a Lambertian ground is its reflectivity
  bool is_reflectivity =
      boost::dynamic_pointer_cast<GroundLambertianPiecewise>(ground) != nullptr;
  std::vector<AutoDerivative<double>> surface_value;
  Array<float, 1> oss_emiss(surface_grid.value.rows());
  for(int point_index = 0; point_index < surface_grid.value.rows();
      point_index++) {
    AutoDerivative<double> v = ground->surface_parameter(
        surface_grid.value(point_index), sensor_index)(0);
    surface_value.push_back(v);
    oss_emiss(point_index) =
        static_cast<float>(is_reflectivity ? 1.0 - v.value() : v.value());
  }
  Array<float, 1> oss_refl(1.0 - oss_emiss);

  /* TODO: Clouds disabled */
  float scale_cld = 0.0;
  float pressure_cld = 0.0;
  int num_cld =
      2; // Note in example: "dummy space, following the setup in main_ir.f90"
  Array<float, 1> ext_cld(num_cld);
  ext_cld = 0;
  Array<float, 1> cld_grid(num_cld);
  cld_grid = 0;

  float oss_obs_zen_ang =
      static_cast<float>(obs_zen_ang.convert(units::deg).value);
  float oss_sol_zen_ang =
      static_cast<float>(sol_zen_ang.convert(units::deg).value);
  float oss_lat = static_cast<float>(lat.convert(units::deg).value);
  float oss_surf_alt = static_cast<float>(surf_alt.convert(units::m).value);
  boost::shared_ptr<OssModifiedInputs> modified_inputs =
      boost::make_shared<OssModifiedInputs>(
          oss_pressure, oss_temperature, oss_skin_temp, vmr_gas, oss_emiss,
          oss_refl, scale_cld, pressure_cld, ext_cld, oss_surface_grid,
          cld_grid, oss_obs_zen_ang, oss_sol_zen_ang, oss_lat, oss_surf_alt,
          lambertian);

  boost::shared_ptr<OssModifiedOutputs> modified_outputs(
      oss_master->run_fwd_model(sensor_index, modified_inputs));
  cached_outputs = modified_outputs;
  Array<double, 1> rad(cast<double>(modified_outputs->y.value(Range::all())));

  int num_state_variables = 0;
  ArrayAd<double, 1> res(rad.rows(), num_state_variables);
  if(retrieval_flags) {
    num_state_variables += retrieval_flags->num_total_flags();

    res.resize(rad.rows(), num_state_variables);
    /* Fill in jacobians according to retrieval flags */
    Range ra = Range::all();
    Array<double, 2> jac(res.jacobian());
    // The flags give framework's level indexes (top of the atmosphere
    // first), OSS's Jacobians go from the surface up, as do the profiles
    // it was given.
    int num_level = pressure->number_level();
    auto oss_levels = [&](const Array<int, 1>& Level) {
      Array<int, 1> r(Level.rows());
      for(int i = 0; i < r.rows(); ++i) {
        range_check(Level(i), 0, num_level);
        r(i) = num_level - 1 - Level(i);
      }
      return r;
    };
    int sv_idx = 0;
    Array<int, 1> temp_levels(oss_levels(retrieval_flags->temp_levels()));
    fill_jacobian(
        Array<double, 2>(cast<double>(modified_outputs->xk_temp.value)),
        temperature_grid.value, temp_levels, sv_idx, "the temperature", jac,
        sv_idx, temp_levels.rows());
    sv_idx += temp_levels.rows();

    Array<bool, 1> skin_temp_sensors(retrieval_flags->skin_temp_sensors());
    for(int skin_temp_sensor_idx = 0;
        skin_temp_sensor_idx < skin_temp_sensors.rows();
        skin_temp_sensor_idx++) {
      if(skin_temp_sensors(skin_temp_sensor_idx)) {
        // If we are not currently modeling the radiance for a given sensor channel
        // then set the jacobians to zero since it still is part of the retrieval
        // vector structure
        jac(ra, sv_idx) = 0.0;
        if(sensor_index == skin_temp_sensor_idx) {
          Array<double, 2> dy_dq(rad.rows(), 1);
          dy_dq(ra, 0) = cast<double>(modified_outputs->xk_tskin.value);
          ArrayAd<double, 1> q(1, skin_temp.number_variable());
          q(0) = skin_temp;
          Array<int, 1> index(1);
          index = 0;
          fill_jacobian(dy_dq, q, index, sv_idx, "the skin temperature", jac,
                        sv_idx, 1);
        }
        sv_idx++;
      }
    }

    int gas_jacob_index = 0;
    std::vector<Array<int, 1>> gas_levels(retrieval_flags->gas_levels());
    for(std::size_t gas_index = 0; gas_index < gas_levels.size(); ++gas_index) {
      if(gas_levels[gas_index].rows() == 0)
        continue;
      // OSS's derivative is by the logarithm of the VMR
      const Array<double, 1>& v = vmr_grid[gas_index].value();
      Array<double, 2> dy_dvmr(rad.rows(), num_level);
      for(int i = 0; i < num_level; ++i) {
        if(v(i) == 0) {
          Exception e;
          e << "OssForwardModel: " << vmr[gas_index]->gas_name()
            << " is retrieved and has a VMR of 0 at a level, where OSS has no "
            << "derivative (it is by the logarithm of the VMR)";
          throw e;
        }
        dy_dvmr(ra, i) = cast<double>(modified_outputs->xk_out_gas.value(
                             gas_jacob_index, ra, i)) /
                         v(i);
      }
      fill_jacobian(dy_dvmr, vmr_grid[gas_index],
                    oss_levels(gas_levels[gas_index]), sv_idx,
                    "the VMR of " + vmr[gas_index]->gas_name(), jac, sv_idx,
                    gas_levels[gas_index].rows());
      sv_idx += gas_levels[gas_index].rows();
      gas_jacob_index++;
    }

    // OSS has a derivative by the emissivity and one by the reflectivity,
    // each with the other kept; here the two always add up to 1.
    Array<double, 2> dy_demis(cast<double>(modified_outputs->xk_em.value) -
                              cast<double>(modified_outputs->xk_rf.value));
    int num_var = 0;
    for(const auto& v : surface_value)
      num_var = std::max(num_var, v.number_variable());
    ArrayAd<double, 1> q(static_cast<int>(surface_value.size()), num_var);
    for(std::size_t i = 0; i < surface_value.size(); ++i)
      q(static_cast<int>(i)) = surface_value[i];
    // The ground is one or the other. Without a state vector its flags
    // stand for that quantity.
    Array<int, 1> emis_points(retrieval_flags->emissivity_flags());
    Array<int, 1> refl_points(retrieval_flags->reflectivity_flags());
    if((emis_points.rows() > 0 && is_reflectivity && !q.is_constant()) ||
       (refl_points.rows() > 0 && !is_reflectivity && !q.is_constant()))
      throw Exception("OssForwardModel: the retrieval flags have the "
                      "emissivity of a ground that gives the reflectivity, or "
                      "the reverse");
    const int first_col = sv_idx;
    const int num_col = emis_points.rows() + refl_points.rows();
    fill_jacobian(dy_demis, q, emis_points, sv_idx, "the emissivity", jac,
                  first_col, num_col);
    sv_idx += emis_points.rows();
    fill_jacobian(Array<double, 2>(-dy_demis), q, refl_points, sv_idx,
                  "the reflectivity", jac, first_col, num_col);
    sv_idx += refl_points.rows();

    if(sv_idx != num_state_variables) {
      throw Exception("Number of counted SV elements and actually assigned "
                      "elements did not match");
    }
  }
  res.value() = rad;
  Spectrum convolved_spec(spectral_domain(sensor_index),
                          SpectralRange(res, Unit("W / (m^2 sr cm^{-1})")));
  notify_spectrum_update(convolved_spec, "convolved", sensor_index);
  return convolved_spec;
}

void OssForwardModel::setup_retrieval(
    const boost::shared_ptr<OssRetrievalFlags>& Retrieval_flags)
{
  if(is_setup) {
    throw Exception("Too late to setup retrieval. setup_retrieval() first then "
                    "setup_grid()");
  }
  retrieval_flags = Retrieval_flags;
}

void OssForwardModel::notify_spectrum_update(const Spectrum& updated_spec,
                                             const std::string& spec_name,
                                             int sensor_index) const
{
  if(olist.size() > 0)
    notify_update_do(boost::make_shared<NamedSpectrum>(updated_spec, spec_name,
                                                       sensor_index));
}
