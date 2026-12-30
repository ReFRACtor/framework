#include "spurr_rt.h"
#include "fp_serialize_support.h"
#include "logger.h"
#include "ostream_pad.h"
#include <cmath>
#include <utility>

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void SpurrRt::serialize(Archive& ar, const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(RadiativeTransferSingleWn) &
      FP_BASE_OBJECT_NVP(ObserverRtAtmosphere) & FP_NVP(do_solar_sources) &
      FP_NVP(do_thermal_emission) & FP_NVP_(ground) & FP_NVP(sza) &
      FP_NVP(zen) & FP_NVP(azm);
  FP_SPLIT_SAVE_LOAD(ar, version);
}

template<class Archive>
void SpurrRt::save(Archive& ar,
                   [[maybe_unused]] const unsigned int version) const
{
  bool rt_serialized = SpurrRt::serialize_full_state;
  ar& FP_NVP(rt_serialized);
  if(rt_serialized)
    ar& FP_NVP_(rt_driver);
  else if(rt_driver_ && rt_driver_->has_unsaved_settings())
    Logger::warning()
        << "Settings written directly into the Fortran types of an RT driver "
           "aren't saved, set them again after reading, or set "
           "SpurrRt::serialize_full_state to save all of it\n";
}

template<class Archive>
void SpurrRt::load(Archive& ar, [[maybe_unused]] const unsigned int version)
{
  bool rt_serialized;
  ar& FP_NVP(rt_serialized);
  if(rt_serialized)
    ar& FP_NVP_(rt_driver);
}

FP_IMPLEMENT(SpurrRt);

// For debugging purposes, it can be useful to dump out the input
// used by this class. We'll leave this code in place, in case we
// need it again, but normally this turned off.
const bool dump_data = false;

bool SpurrRt::serialize_full_state = false;

//-----------------------------------------------------------------------
/// Constructor.
///
/// \param Atm The atmpsphere to use
/// \param Stokes_coef The Stokes coefficients.
/// \param Sza Solar zenith angle. This is in degrees, and should be
///     in the range 0 to 90, and have size number_spectrometer()
/// \param Zen Zenith angle (degrees), in range 0 to 90, and have size
///      number_spectrometer()
/// \param Azm Azimuth angle (degrees), in range 0 to 360, and have size
///      number_spectrometer()
//-----------------------------------------------------------------------

SpurrRt::SpurrRt(const boost::shared_ptr<RtAtmosphere>& Atm,
                 const boost::shared_ptr<StokesCoefficient>& Stokes_coef,
                 const blitz::Array<double, 1>& Sza,
                 const blitz::Array<double, 1>& Zen,
                 const blitz::Array<double, 1>& Azm, const bool do_solar,
                 const bool do_thermal)
  : RadiativeTransferSingleWn(Stokes_coef, Atm), do_solar_sources(do_solar),
    do_thermal_emission(do_thermal), ground_(Atm->ground()), sza(Sza.copy()),
    zen(Zen.copy()), azm(Azm.copy()), alt_spec_index_cache(-1),
    geo_valid(false), geo_sza(0), geo_zen(0), geo_azm(0)
{
  if(sza.rows() != number_spectrometer() ||
     zen.rows() != number_spectrometer() || azm.rows() != number_spectrometer())
    throw Exception(
        "Sza, Zen, and Atm all need to be size number_spectrometer()");
  for(int i = 0; i < number_spectrometer(); ++i) {
    range_check(sza(i), 0.0, 90.0);
    range_check_inclusive(azm(i), 0.0, 360.0);
    check_view_zenith(zen(i));
  }

  // Watch atmosphere for changes, so we clear cache if needed.
  atm->add_observer(*this);
}

//-----------------------------------------------------------------------
/// Constructor without default geometry. The calls then have to give the
/// geometry, with stokes_single_wn_with_geometry.
///
/// \param Atm The atmpsphere to use
/// \param Stokes_coef The Stokes coefficients.
//-----------------------------------------------------------------------

SpurrRt::SpurrRt(const boost::shared_ptr<RtAtmosphere>& Atm,
                 const boost::shared_ptr<StokesCoefficient>& Stokes_coef,
                 const bool do_solar, const bool do_thermal)
  : RadiativeTransferSingleWn(Stokes_coef, Atm), do_solar_sources(do_solar),
    do_thermal_emission(do_thermal), ground_(Atm->ground()), sza(), zen(),
    azm(), alt_spec_index_cache(-1), geo_valid(false), geo_sza(0), geo_zen(0),
    geo_azm(0)
{
  atm->add_observer(*this);
}

//-----------------------------------------------------------------------
/// The calls without a geometry use the default geometry of the
/// constructor, which an object built without one does not have.
//-----------------------------------------------------------------------

void SpurrRt::check_default_geometry() const
{
  if(sza.rows() == 0)
    throw Exception("This RT object was built without a geometry; use "
                    "stokes_single_wn_with_geometry (or the multi-view calls)");
}

//-----------------------------------------------------------------------
/// Give the driver the number of layers and the surface type, if the
/// atmosphere changed. The ground may have another surface type than the
/// last time without that (e.g. GroundWithCloudHandling, when the cloud
/// is switched on), and nothing tells us so: the atmosphere doesn't
/// observe its ground. Ask it.
//-----------------------------------------------------------------------

void SpurrRt::update_driver_atmosphere() const
{
  if(!atm_changed && rt_driver_->surface_type() == surface_type())
    return;
  rt_driver_->notify_update(*atm);
  alt_spec_index_cache = -1;
  geo_valid = false;
  atm_changed = false;
}

//-----------------------------------------------------------------------
/// Update the altitude information. This can change the number of
/// layers if desired.
//-----------------------------------------------------------------------

void SpurrRt::update_altitude(int spec_index) const
{
  if(spec_index == alt_spec_index_cache)
    return;
  alt_spec_index_cache = spec_index;

  // Set layers into LIDORT inputs
  Array<double, 1> atm_alt(
      atm->altitude(spec_index).convert(units::km).value.value());

  rt_driver_->setup_height_grid(atm_alt);
  if(dump_data)
    std::cout << "# atm_alt:\n" << atm_alt << "\n";
}

//-----------------------------------------------------------------------
/// Range check of a geometry in degrees, as for the constructor.
//-----------------------------------------------------------------------

void SpurrRt::check_geometry(double Sza, double Zen, double Azm)
{
  range_check(Sza, 0.0, 90.0);
  range_check_inclusive(Azm, 0.0, 360.0);
  check_view_zenith(Zen);
}

//-----------------------------------------------------------------------
/// Update the geometry if necessary. It only needs to be set in the
/// drivers when the angles change (or after a change of atmosphere or a
/// multi-view call left other geometry in them), so the wavenumbers of one
/// target share one set up.
//-----------------------------------------------------------------------

void SpurrRt::update_geometry(double Sza, double Zen, double Azm) const
{
  if(geo_valid && Sza == geo_sza && Zen == geo_zen && Azm == geo_azm)
    return;

  // Mark the geometry as set only once the drivers accepted it, so a
  // geometry they refuse is tried again by the next call
  geo_valid = false;
  rt_driver_->brdf_driver()->setup_geometry(Sza, Azm, Zen);
  rt_driver_->setup_geometry(Sza, Azm, Zen);
  geo_sza = Sza;
  geo_zen = Zen;
  geo_azm = Azm;
  geo_valid = true;
  if(dump_data)
    std::cout << "# Geometry:\n" << Sza << "\n" << Azm << "\n" << Zen << "\n";
}

// See base class for description of this
Array<double, 1> SpurrRt::stokes_single_wn(
    double Wn, int Spec_index,
    const boost::shared_ptr<OpticalProperties>& Opt_prop) const
{
  check_default_geometry();
  range_check(Spec_index, 0, sza.rows());
  return stokes_geometry(Wn, Spec_index, sza(Spec_index), zen(Spec_index),
                         azm(Spec_index), Opt_prop);
}

// See header for description of this
Array<double, 1> SpurrRt::stokes_single_wn_with_geometry(
    double Wn, int Spec_index, double Sza, double Zen, double Azm,
    const boost::shared_ptr<OpticalProperties>& Opt_prop) const
{
  check_geometry(Sza, Zen, Azm);
  return stokes_geometry(Wn, Spec_index, Sza, Zen, Azm, Opt_prop);
}

Array<double, 1> SpurrRt::stokes_geometry(
    double Wn, int Spec_index, double Sza, double Zen, double Azm,
    const boost::shared_ptr<OpticalProperties>& Opt_prop) const
{
  // Obtain Wn and Spec_index dependent inputs

  int nscatt = rt_driver_->number_scattering_matrix_elements();
  Array<double, 1> od_in, ssa_in;
  Array<double, 3> pf;
  if(Opt_prop) {
    od_in.reference(Opt_prop->total_optical_depth().value());
    ssa_in.reference(Opt_prop->total_single_scattering_albedo().value());
    if(number_moment() > 0)
      pf.reference(
          Opt_prop->total_phase_function_moments(number_moment(), nscatt)
              .value());
  } else {
    od_in.reference(atm->optical_depth_wrt_rt(Wn, Spec_index).value());
    ssa_in.reference(
        atm->single_scattering_albedo_wrt_rt(Wn, Spec_index).value());
    if(number_moment() > 0)
      pf.reference(atm->phase_function_moments_wrt_rt(Wn, Spec_index,
                                                      number_moment(), nscatt)
                       .value());
  }

  update_driver_atmosphere();

  // Update user levels if necessary
  update_altitude(Spec_index);

  // Update geometry if necessary
  update_geometry(Sza, Zen, Azm);

  // Updae thermal emission inputs if enabled
  if(do_thermal_emission) {
    rt_driver_->setup_thermal_inputs(
        atm->surface_blackbody(Wn, Spec_index).value(),
        atm->atmosphere_blackbody(Wn, Spec_index).value());
  }

  // Set up BRDF inputs, here we throw away the jacobian
  // value of the surface parameters
  ArrayAd<double, 1> surface_parameters(
      atm->ground()->surface_parameter(Wn, Spec_index));
  ArrayAd<double, 1> lidort_surface =
      rt_driver_->brdf_driver()->setup_brdf_inputs(surface_type(),
                                                   surface_parameters);

  // Set up LIDORT inputs and run
  rt_driver_->setup_optical_inputs(od_in, ssa_in, pf);
  rt_driver_->clear_linear_inputs();
  rt_driver_->calculate_rt();

  // Copy values from RT driver
  // Number of stokes returned from driver may be less than configuration of RT module
  Array<double, 1> stokes_in(rt_driver_->get_intensity());
  Array<double, 1> stokes_out(number_stokes());
  stokes_out = 0;
  stokes_out(Range(0, stokes_in.rows() - 1)) = stokes_in;

  // Check for NaN values
  for(int sidx = 0; sidx < stokes_in.rows(); sidx++) {
    if(std::isnan(stokes_out(sidx))) {
      Exception err_msg;
      err_msg << "SpurrRt encountered a NaN in the radiance for stokes index: "
              << sidx;
      throw err_msg;
    }
  }

  return stokes_out;
}

// See base class for description of this
ArrayAd<double, 1> SpurrRt::stokes_and_jacobian_single_wn(
    double Wn, int Spec_index,
    const boost::shared_ptr<OpticalProperties>& Opt_prop) const
{
  check_default_geometry();
  range_check(Spec_index, 0, sza.rows());
  return stokes_and_jacobian_geometry(Wn, Spec_index, sza(Spec_index),
                                      zen(Spec_index), azm(Spec_index),
                                      Opt_prop);
}

// See header for description of this
ArrayAd<double, 1> SpurrRt::stokes_and_jacobian_single_wn_with_geometry(
    double Wn, int Spec_index, double Sza, double Zen, double Azm,
    const boost::shared_ptr<OpticalProperties>& Opt_prop) const
{
  check_geometry(Sza, Zen, Azm);
  return stokes_and_jacobian_geometry(Wn, Spec_index, Sza, Zen, Azm, Opt_prop);
}

ArrayAd<double, 1> SpurrRt::stokes_and_jacobian_geometry(
    double Wn, int Spec_index, double Sza, double Zen, double Azm,
    const boost::shared_ptr<OpticalProperties>& Opt_prop) const
{

  // Obtain Wn and Spec_index dependent inputs
  int nscatt = rt_driver_->number_scattering_matrix_elements();
  ArrayAd<double, 1> od, ssa;
  ArrayAd<double, 3> pf;
  Array<double, 3> jac_iv(0, 0, 0);
  if(Opt_prop) {
    od.reference(Opt_prop->total_optical_depth());
    ssa.reference(Opt_prop->total_single_scattering_albedo());
    if(number_moment() > 0)
      pf.reference(
          Opt_prop->total_phase_function_moments(number_moment(), nscatt));
    jac_iv.reference(Opt_prop->intermediate_jacobian());
  } else {
    od.reference(atm->optical_depth_wrt_rt(Wn, Spec_index));
    ssa.reference(atm->single_scattering_albedo_wrt_rt(Wn, Spec_index));
    if(number_moment() > 0)
      pf.reference(atm->phase_function_moments_wrt_rt(Wn, Spec_index,
                                                      number_moment(), nscatt));
    jac_iv.reference(atm->intermediate_jacobian(Wn, Spec_index));
  }

  update_driver_atmosphere();

  // Update user levels if necessary
  update_altitude(Spec_index);

  // Update geometry if necessary
  update_geometry(Sza, Zen, Azm);

  // Updae thermal emission inputs if enabled
  AutoDerivative<double> surface_bb;
  ArrayAd<double, 1> atmos_bb;
  if(do_thermal_emission) {
    surface_bb = atm->surface_blackbody(Wn, Spec_index);
    atmos_bb = atm->atmosphere_blackbody(Wn, Spec_index);
    rt_driver_->setup_thermal_inputs(surface_bb.value(), atmos_bb.value());
  }

  // Setup surface
  ArrayAd<double, 1> surface_parameters(
      atm->ground()->surface_parameter(Wn, Spec_index));
  ArrayAd<double, 1> lidort_surface =
      rt_driver_->brdf_driver()->setup_brdf_inputs(surface_type(),
                                                   surface_parameters);

  // Set up LIDORT inputs and run
  rt_driver_->setup_optical_inputs(od.value(), ssa.value(), pf.value());

  bool do_surface_pd = !surface_parameters.is_constant();
  if(dump_data && fabs(Wn - 13050.47) < 0.005)
    std::cout << "# Surface type:\n " << std::to_underlying(surface_type())
              << "\n"
              << "# Surface paramters:\n"
              << surface_parameters << "\n"
              << "# Od:\n"
              << od << "\n"
              << "# SSA:\n"
              << ssa << "\n"
              << "# PF:\n"
              << pf << "\n"
              << "# Do surface pd:\n"
              << do_surface_pd << "\n";

  rt_driver_->setup_linear_inputs(od, ssa, pf, do_surface_pd);
  rt_driver_->calculate_rt();

  // Copy values from LIDORT
  Array<double, 1> rad_driver(rt_driver_->get_intensity());

  Array<double, 3> jac_atm;
  Array<double, 2> jac_surf_param;
  Array<double, 1> jac_surf_temp;
  Array<double, 2> jac_atm_temp;
  rt_driver_->copy_jacobians(jac_atm, jac_surf_param, jac_surf_temp,
                             jac_atm_temp);

  return state_vector_jacobian(
      rad_driver, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp, jac_iv,
      lidort_surface, do_surface_pd, surface_bb, atmos_bb);
}

//-----------------------------------------------------------------------
/// To speed up the calculation, the Atmosphere Jacobian was
/// calculated relative to the RtAtmosphere "intermediate
/// variables". The Surface Jacobian was calculated relative to the
/// surface parameters. For both of these, calculate these relative to
/// the state vector variables. Then sum the Atmosphere Jacobian over
/// the layers and add in the surface Jacobian to give us the total
/// Jacobian to the reflectance with respect to the state vector.
///
/// The inputs are for one geometry, as returned by the driver's
/// copy_jacobians.
//-----------------------------------------------------------------------

ArrayAd<double, 1> SpurrRt::state_vector_jacobian(
    const Array<double, 1>& rad_driver, const Array<double, 3>& jac_atm,
    const Array<double, 2>& jac_surf_param,
    const Array<double, 1>& jac_surf_temp, const Array<double, 2>& jac_atm_temp,
    const Array<double, 3>& jac_iv, const ArrayAd<double, 1>& lidort_surface,
    bool do_surface_pd, const AutoDerivative<double>& surface_bb,
    const ArrayAd<double, 1>& atmos_bb) const
{
  ArrayAd<double, 1> rad_jac(number_stokes(), jac_iv.depth());
  rad_jac = 0;

  // jacobian() of a const ArrayAd returns a new array object (a counted
  // reference, not a copy of the data) on each call, so take it once here
  // rather than in the loops below. Local references to the arrays also
  // let the compiler keep their strides in registers.
  Array<double, 3> jac_atm_l(jac_atm), jac_iv_l(jac_iv);
  Array<double, 2> surface_jac(lidort_surface.jacobian());
  Array<double, 2> atmos_bb_jac(atmos_bb.jacobian());
  int n_surf = min(jac_surf_param.rows(), surface_jac.rows());

  for(int stokes_idx = 0; stokes_idx < rad_driver.rows(); stokes_idx++) {

    Array<double, 1> jac(jac_iv.depth());
    for(int st_idx = 0; st_idx < jac.rows(); ++st_idx) {
      double val = 0;

      // dimensions swapped on jac_iv and jac_atm
      // jac_atm is njac x nlayer
      // jac_iv  is nlayer x njac
      for(int lay_idx = 0; lay_idx < jac_iv_l.rows(); ++lay_idx) {
        for(int var_idx = 0; var_idx < jac_iv_l.cols(); ++var_idx) {
          val += jac_atm_l(var_idx, lay_idx, stokes_idx) *
                 jac_iv_l(lay_idx, var_idx, st_idx);
        }
      }

      // Blackbody is on levels (nlayer + 1), not layers; looping over
      // layers above dropped the surface-level atmospheric emission term.
      if(do_thermal_emission and !atmos_bb.is_constant()) {
        for(int lev_idx = 0; lev_idx < atmos_bb.rows(); ++lev_idx)
          val +=
              jac_atm_temp(lev_idx, stokes_idx) * atmos_bb_jac(lev_idx, st_idx);
      }

      if(do_surface_pd) {
        // The min() here ensures that we only loop over the number of parameters that
        // either the RT or source parameters both have
        // LIDORT will have a jac_surf_param larger insize (hardcoded allocation) than
        // lidort_surface.jacobian()
        // 2stream has a jac_surf_param smaller than lidort_surface because due to the way
        // it is set up no parameter index is available for shadowing when using
        // coxmunk mode
        for(int m = 0; m < n_surf; ++m) {
          val += jac_surf_param(m, stokes_idx) * surface_jac(m, st_idx);
        }
      }

      if(do_thermal_emission and !surface_bb.is_constant()) {
        val += surface_bb.gradient()(st_idx) * jac_surf_temp(stokes_idx);
      }

      jac(st_idx) = val;
    }

    // Assign value for each stokes index
    rad_jac(stokes_idx) = AutoDerivative<double>(rad_driver(stokes_idx), jac);

    // Check for NaN from lidort
    if(std::isnan(rad_driver(stokes_idx))) {
      Exception err_msg;
      err_msg << "SpurrRt encountered a NaN in the radiance for stokes index: "
              << stokes_idx;
      throw err_msg;
    }

    if(any(blitz_isnan(jac))) {
      Exception err_msg;
      err_msg << "SpurrRt encountered a NaN in the jacobian for stokes index"
              << stokes_idx;
      throw err_msg;
    }
  }

  return rad_jac;
}

//-----------------------------------------------------------------------
/// Set up a multi-view geometry for one call. The single geometry is
/// set again by the next update_geometry.
//-----------------------------------------------------------------------

void SpurrRt::update_multi_view_geometry(const Array<double, 1>& Sza,
                                         const Array<double, 1>& Zen,
                                         const Array<double, 1>& Azm) const
{
  if(Zen.rows() != Azm.rows())
    throw Exception("Zen and Azm need to be the same size");
  for(int i = 0; i < Sza.rows(); ++i)
    range_check(Sza(i), 0.0, 90.0);
  for(int i = 0; i < Zen.rows(); ++i) {
    check_view_zenith(Zen(i));
    range_check_inclusive(Azm(i), 0.0, 360.0);
  }
  geo_valid = false;
  rt_driver_->setup_multi_view_geometry(Sza, Azm, Zen);
}

// See header for description of this
Array<double, 2> SpurrRt::stokes_multi_view_single_wn(
    double Wn, int Spec_index, const Array<double, 1>& Sza,
    const Array<double, 1>& Zen, const Array<double, 1>& Azm,
    const boost::shared_ptr<OpticalProperties>& Opt_prop) const
{
  if(do_thermal_emission)
    throw Exception("Multi-view calls do not include thermal emission");
  int nscatt = rt_driver_->number_scattering_matrix_elements();
  Array<double, 1> od_in, ssa_in;
  Array<double, 3> pf;
  if(Opt_prop) {
    od_in.reference(Opt_prop->total_optical_depth().value());
    ssa_in.reference(Opt_prop->total_single_scattering_albedo().value());
    if(number_moment() > 0)
      pf.reference(
          Opt_prop->total_phase_function_moments(number_moment(), nscatt)
              .value());
  } else {
    od_in.reference(atm->optical_depth_wrt_rt(Wn, Spec_index).value());
    ssa_in.reference(
        atm->single_scattering_albedo_wrt_rt(Wn, Spec_index).value());
    if(number_moment() > 0)
      pf.reference(atm->phase_function_moments_wrt_rt(Wn, Spec_index,
                                                      number_moment(), nscatt)
                       .value());
  }

  update_driver_atmosphere();
  update_altitude(Spec_index);
  update_multi_view_geometry(Sza, Zen, Azm);

  ArrayAd<double, 1> surface_parameters(
      atm->ground()->surface_parameter(Wn, Spec_index));
  ArrayAd<double, 1> lidort_surface =
      rt_driver_->brdf_driver()->setup_brdf_inputs(surface_type(),
                                                   surface_parameters);

  rt_driver_->setup_optical_inputs(od_in, ssa_in, pf);
  rt_driver_->clear_linear_inputs();
  rt_driver_->calculate_rt();

  Array<double, 2> stokes_in(rt_driver_->get_multi_view_intensity());
  Array<double, 2> stokes_out(stokes_in.rows(), number_stokes());
  stokes_out = 0;
  stokes_out(Range::all(), Range(0, stokes_in.cols() - 1)) = stokes_in;
  if(any(blitz_isnan(stokes_out)))
    throw Exception("SpurrRt encountered a NaN in the multi-view radiance");
  return stokes_out;
}

// See header for description of this
ArrayAd<double, 2> SpurrRt::stokes_and_jacobian_multi_view_single_wn(
    double Wn, int Spec_index, const Array<double, 1>& Sza,
    const Array<double, 1>& Zen, const Array<double, 1>& Azm,
    const boost::shared_ptr<OpticalProperties>& Opt_prop) const
{
  if(do_thermal_emission)
    throw Exception("Multi-view calls do not include thermal emission");
  int nscatt = rt_driver_->number_scattering_matrix_elements();
  ArrayAd<double, 1> od, ssa;
  ArrayAd<double, 3> pf;
  Array<double, 3> jac_iv(0, 0, 0);
  if(Opt_prop) {
    od.reference(Opt_prop->total_optical_depth());
    ssa.reference(Opt_prop->total_single_scattering_albedo());
    if(number_moment() > 0)
      pf.reference(
          Opt_prop->total_phase_function_moments(number_moment(), nscatt));
    jac_iv.reference(Opt_prop->intermediate_jacobian());
  } else {
    od.reference(atm->optical_depth_wrt_rt(Wn, Spec_index));
    ssa.reference(atm->single_scattering_albedo_wrt_rt(Wn, Spec_index));
    if(number_moment() > 0)
      pf.reference(atm->phase_function_moments_wrt_rt(Wn, Spec_index,
                                                      number_moment(), nscatt));
    jac_iv.reference(atm->intermediate_jacobian(Wn, Spec_index));
  }

  update_driver_atmosphere();
  update_altitude(Spec_index);
  update_multi_view_geometry(Sza, Zen, Azm);

  ArrayAd<double, 1> surface_parameters(
      atm->ground()->surface_parameter(Wn, Spec_index));
  ArrayAd<double, 1> lidort_surface =
      rt_driver_->brdf_driver()->setup_brdf_inputs(surface_type(),
                                                   surface_parameters);

  rt_driver_->setup_optical_inputs(od.value(), ssa.value(), pf.value());
  bool do_surface_pd = !surface_parameters.is_constant();
  rt_driver_->setup_linear_inputs(od, ssa, pf, do_surface_pd);
  rt_driver_->calculate_rt();

  Array<double, 2> rad_driver(rt_driver_->get_multi_view_intensity());
  Array<double, 4> jac_atm;
  Array<double, 3> jac_surf_param;
  Array<double, 2> jac_surf_temp;
  Array<double, 3> jac_atm_temp;
  rt_driver_->copy_multi_view_jacobians(jac_atm, jac_surf_param, jac_surf_temp,
                                        jac_atm_temp);

  Range ra = Range::all();
  int ngeom = rad_driver.rows();
  ArrayAd<double, 2> res(ngeom, number_stokes(), jac_iv.depth());
  AutoDerivative<double> no_surface_bb;
  ArrayAd<double, 1> no_atmos_bb;
  for(int g = 0; g < ngeom; ++g) {
    // The thermal terms are not used, thermal emission is excluded above
    ArrayAd<double, 1> r = state_vector_jacobian(
        rad_driver(g, ra), jac_atm(g, ra, ra, ra), jac_surf_param(g, ra, ra),
        Array<double, 1>(), Array<double, 2>(), jac_iv, lidort_surface,
        do_surface_pd, no_surface_bb, no_atmos_bb);
    res.value()(g, ra) = r.value();
    res.jacobian()(g, ra, ra) = r.jacobian();
  }
  return res;
}

//-----------------------------------------------------------------------
/// Print to a stream.
//-----------------------------------------------------------------------

void SpurrRt::print(std::ostream& Os, bool Short_form) const
{
  Os << "SpurrRt\n";
  OstreamPad opad1(Os, "  ");
  RadiativeTransferSingleWn::print(opad1, Short_form);
  opad1.strict_sync();
  OstreamPad opad(Os, "    ");
  Os << "  Solar zenith angle: \n";
  opad << sza << "\n";
  opad.strict_sync();
  Os << "  Zenith angle: \n";
  opad << zen << "\n";
  opad.strict_sync();
  Os << "  Azimuth angle: \n";
  opad << azm << "\n";
  opad.strict_sync();

  opad << "\n";
  opad.strict_sync();
}
