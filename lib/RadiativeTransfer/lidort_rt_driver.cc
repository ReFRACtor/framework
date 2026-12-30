#include "lidort_rt_driver.h"
#include "fp_serialize_support.h"
#include "fp_exception.h"
#include "linear_algebra.h"
#include "ground.h"
#include "ostream_pad.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void LidortRtDriver::serialize(Archive& ar, const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(MultiScattRtDriver) & FP_NVP_(lidort_interface);
  FP_SPLIT_SAVE_LOAD(ar, version);
}

template<class Archive>
void LidortRtDriver::save([[maybe_unused]] Archive& a,
                          [[maybe_unused]] const unsigned int version) const
{
  // Nothing more to do
}

template<class Archive>
void LidortRtDriver::load([[maybe_unused]] Archive& ar,
                          [[maybe_unused]] const unsigned int version)
{
  // Recreate RT pars, no need to serialize this object
  rt_pars_.reset(new Lidort_Pars());
}

FP_IMPLEMENT(LidortRtDriver);

//=======================================================================
// LidortRtDriver
//=======================================================================

LidortRtDriver::LidortRtDriver(int nstream, int nmoment,
                               bool do_multi_scatt_only,
                               SpurrBrdfType surface_type,
                               const blitz::Array<double, 1>& zen,
                               bool pure_nadir, bool Do_solar_sources,
                               bool Do_thermal_emission,
                               bool Do_thermal_scattering)
  : MultiScattRtDriver(Do_solar_sources, Do_thermal_emission)
{
  initialize_interface(nstream, nmoment);
  initialize_brdf(surface_type);
  initialize_rt(nstream, nmoment, Do_solar_sources, Do_thermal_emission,
                Do_thermal_scattering);

  // Set up scatting mode based on viewing zenith angle
  setup_sphericity(zen, do_multi_scatt_only, pure_nadir);
  keep_constructed_settings();
}

void LidortRtDriver::initialize_interface(int nstream, int nmoment)
{
  rt_pars_.reset(new Lidort_Pars());
  brdf_driver_.reset(new LidortBrdfDriver(nstream, nmoment));
  lidort_interface_.reset(new Lidort_Lps_Masters());

  // Check inputs against sizes allowed by LIDORT
  range_check(nstream, 1, rt_pars_->maxstreams() + 1);
  range_check(nmoment, 2, rt_pars_->maxmoments_input() + 1);
}

void LidortRtDriver::initialize_rt(int nstream, int nmoment,
                                   bool Do_solar_sources,
                                   bool Do_thermal_emission,
                                   bool Do_thermal_scattering)
{
  MultiScattRtDriver::initialize_rt(nstream, nmoment, Do_solar_sources,
                                    Do_thermal_emission, Do_thermal_scattering);

  // LIDORT specific
  // Always use BRDF supplement, don't use specialized lambertian_albedo mode
  Lidort_Fixed_Boolean& lid_fboolean_inputs =
      lidort_interface_->lidort_fixin().f_bool();
  lid_fboolean_inputs.ts_do_brdf_surface(true);
}

std::vector<int> LidortRtDriver::settings() const
{
  std::vector<int> res = MultiScattRtDriver::settings();
  res.push_back(lidort_interface_->lidort_modin().mbool().ts_do_no_azimuth());
  return res;
}

void LidortRtDriver::settings(const std::vector<int>& V)
{
  if(V.empty())
    throw Exception("LidortRtDriver: no settings given");
  MultiScattRtDriver::settings(std::vector<int>(V.begin(), V.end() - 1));
  lidort_interface_->lidort_modin().mbool().ts_do_no_azimuth(V.back() != 0);
}

/// Set plane parallel sphericity
void LidortRtDriver::set_plane_parallel()
{
  MultiScattRtDriver::set_plane_parallel();

  // LIDORT specific
  Lidort_Modified_Boolean& mboolean_inputs =
      lidort_interface_->lidort_modin().mbool();
  mboolean_inputs.ts_do_no_azimuth(true);
}

/// Set pseudo spherical sphericity
void LidortRtDriver::set_pseudo_spherical()
{
  MultiScattRtDriver::set_pseudo_spherical();

  // LIDORT specific
  Lidort_Modified_Boolean& mboolean_inputs =
      lidort_interface_->lidort_modin().mbool();
  mboolean_inputs.ts_do_no_azimuth(false);
}

/// Set plane parallel plus single scattering correction
void LidortRtDriver::set_plane_parallel_plus_ss_correction()
{
  MultiScattRtDriver::set_plane_parallel_plus_ss_correction();

  // LIDORT specific
  Lidort_Modified_Boolean& mboolean_inputs =
      lidort_interface_->lidort_modin().mbool();
  mboolean_inputs.ts_do_no_azimuth(false);
}

/// Set line of sight mode
void LidortRtDriver::set_line_of_sight()
{
  MultiScattRtDriver::set_line_of_sight();

  // LIDORT specific
  Lidort_Modified_Boolean& mboolean_inputs =
      lidort_interface_->lidort_modin().mbool();
  mboolean_inputs.ts_do_no_azimuth(false);
}

void LidortRtDriver::setup_phase_function(const blitz::Array<double, 3>& pf)
{
  // Ranges for copying inputs to method
  Range rall = Range::all();
  Range rlay(0, pf.extent(secondDim) - 1);
  Range rmom(0, pf.extent(firstDim) - 1);

  // For all layers n and threads t, Legrenre moments of
  // the phase function expansion multiplied by (2L+1);
  // initial value (L=0) should always be 1
  // phasmoms_total_input(n, L, t)
  // n = moments, L = layers, t = threads
  Lidort_Fixed_Optical& lid_foptical_inputs =
      lidort_interface_->lidort_fixin().optical();

  Array<double, 2> pf_scalar(pf(rall, rall, 0));

  Array<double, 2> phasmoms(lid_foptical_inputs.ts_phasmoms_total_input());
  phasmoms(rmom, rlay) = where(abs(pf_scalar) > 1e-11, pf_scalar, 1e-11);
  // A call before may have had more moments
  if(pf.rows() <= number_moment())
    phasmoms(Range(pf.rows(), number_moment()), rlay) = 0;
}

void LidortRtDriver::setup_linear_phase_function(const ArrayAd<double, 3>& pf)
{

  int natm_jac = pf.number_variable();

  // Ranges for copying inputs to method
  Range rall = Range::all();
  Range rmom(0, pf.rows() - 1); // number phase function moments
  Range rlay(0, pf.cols() - 1);
  Range rjac(0, natm_jac - 1);
  firstIndex i1;
  secondIndex i2;

  Lidort_Fixed_Linoptical& lid_linoptical =
      lidort_interface_->lidort_linfixin().optical();
  Array<double, 3> l_phasmoms(lid_linoptical.ts_l_phasmoms_total_input());
  if(pf.rows() <= number_moment())
    l_phasmoms(rjac, Range(pf.rows(), number_moment()), rlay) = 0;

  if(pf.is_constant())
    l_phasmoms(rjac, rmom, rlay) = 0.0;
  else {
    Array<double, 2> pf_val_scalar(pf.value()(rall, rall, 0));
    blitz::Array<double, 2> pf_in(
        where(abs(pf_val_scalar) > 1e-11, pf_val_scalar, 1e-11));

    // We need this loop since l_phasmoms and pf variables have jacobian data in different dimensions
    Array<double, 3> pf_jac_scalar(pf.jacobian()(rall, rall, 0, rall));
    for(int jidx = 0; jidx < pf.number_variable(); jidx++)
      l_phasmoms(jidx, rmom, rlay) =
          pf_jac_scalar(rmom, rlay, jidx) / pf_in(rmom, rlay)(i1, i2);
  }
}

/// Copy outputs from BRDF supplement into LIDORT Sup inputs types
void LidortRtDriver::copy_brdf_sup_outputs() const
{

  // Copy BRDF outputs to LIDORT's BRDF inputs
  // Use LIDORT specific interfaces to ensure copying is done in memory correctly
  // Cannot mix VLIDORT and LIDORT BRDF objects here
  Brdf_Sup_Outputs& brdf_outputs = lidort_brdf_interface()->brdf_sup_out();
  Brdf_Linsup_Outputs& brdf_lin_outputs =
      lidort_brdf_interface()->brdf_linsup_out();

  Lidort_Sup_Brdf& lid_brdf = lidort_interface_->lidort_sup().brdf();
  Lidort_Linsup_Brdf& lid_lin_brdf = lidort_interface_->lidort_linsup().brdf();

  lid_brdf.copy_from_sup(brdf_outputs);
  lid_lin_brdf.copy_from_sup(brdf_lin_outputs);
}

const blitz::Array<double, 1> LidortRtDriver::get_intensity() const
{
  // Total Intensity I(t,v,d,T) at output level t, output geometry v,
  // direction d
  Array<double, 1> intensity(1);
  intensity(0) = lidort_interface_->lidort_out().main().ts_intensity()(
      0, 0, output_direction_index());
  return intensity;
}

void LidortRtDriver::copy_jacobians(blitz::Array<double, 3>& jac_atm,
                                    blitz::Array<double, 2>& jac_surf_param,
                                    blitz::Array<double, 1>& jac_surf_temp,
                                    blitz::Array<double, 2>& jac_atm_temp) const
{
  Lidort_Linatmos& lpoutputs = lidort_interface_->lidort_linout().atmos();
  Lidort_Linsurf& lsoutputs = lidort_interface_->lidort_linout().surf();

  Range ra(Range::all());

  // Surface Jacobians KR(r,t,v,d) with respect to surface variable r
  // at output level t, geometry v, direction d
  Array<double, 1> jac_surf_param_interface(
      lsoutputs.ts_surfacewf()(ra, 0, 0, output_direction_index()));
  jac_surf_param.resize(jac_surf_param_interface.rows(), 1);
  jac_surf_param(ra, 0) = jac_surf_param_interface;

  // Get profile jacobians
  // Jacobians K(q,n,t,v,d) with respect to profile atmospheric variable
  // q in layer n, at output level t, geometry v, direction d
  Array<double, 2> jac_atm_interface(
      lpoutputs.ts_profilewf()(ra, ra, 0, 0, output_direction_index()));
  jac_atm.resize(jac_atm_interface.rows(), jac_atm_interface.cols(), 1);
  jac_atm(ra, ra, 0) = jac_atm_interface;

  // Get surface temp jacobian if thermal emission is enabled
  if(do_thermal_emission) {
    jac_surf_temp.resize(1);
    jac_surf_temp(0) =
        lsoutputs.ts_sbbwfs_jacobians()(0, 0, output_direction_index());

    Array<double, 1> jac_atm_temp_interface(
        lpoutputs.ts_abbwfs_jacobians()(0, 0, ra, output_direction_index()));
    jac_atm_temp.resize(jac_atm_temp_interface.rows(), 1);
    jac_atm_temp(ra, 0) = jac_atm_temp_interface;
  }
}

//-----------------------------------------------------------------------
/// Compute several viewing geometries sharing one atmosphere in one
/// LIDORT call, using its doublet geometry mode: each solar zenith angle
/// in Sza with each (relative azimuth, viewing zenith) pair in Azm and
/// Zen. The number of pairs is limited by the smaller of the compiled
/// maximum number of viewing zenith angles and relative azimuths. LIDORT
/// does not allow thermal emission in this mode.
///
/// LIDORT tests the convergence of the Fourier series in azimuth over all
/// the geometries together, so a result can differ from that of a single
/// geometry call by about the Fourier convergence accuracy, the multi-view
/// one being the more converged.
//-----------------------------------------------------------------------

void LidortRtDriver::setup_multi_view_geometry(const Array<double, 1>& sza,
                                               const Array<double, 1>& azm,
                                               const Array<double, 1>& zen)
{
  if(do_thermal_emission)
    throw Exception("LIDORT does not allow thermal emission with more than one "
                    "viewing geometry per call");
  lidort_brdf_driver()->setup_multi_view_geometry(sza, azm, zen);
  setup_doublet_geometry(sza, azm, zen);
}

//-----------------------------------------------------------------------
/// Intensity of every geometry, number_geometry() x 1 (LIDORT is scalar).
//-----------------------------------------------------------------------

const Array<double, 2> LidortRtDriver::get_multi_view_intensity() const
{
  int ngeom = number_geometry();
  Array<double, 2> stokes(ngeom, 1);
  const Array<double, 3>& ts_intensity =
      lidort_interface_->lidort_out().main().ts_intensity();
  int didx = output_direction_index();
  for(int g = 0; g < ngeom; ++g)
    stokes(g, 0) = ts_intensity(0, g, didx);
  return stokes;
}

//-----------------------------------------------------------------------
/// Jacobians of every geometry, with the geometry as the first dimension
/// and the rest as in copy_jacobians.
//-----------------------------------------------------------------------

void LidortRtDriver::copy_multi_view_jacobians(
    Array<double, 4>& jac_atm, Array<double, 3>& jac_surf_param,
    Array<double, 2>& jac_surf_temp, Array<double, 3>& jac_atm_temp) const
{
  Lidort_Linatmos& lpoutputs = lidort_interface_->lidort_linout().atmos();
  Lidort_Linsurf& lsoutputs = lidort_interface_->lidort_linout().surf();

  Range ra(Range::all());
  int didx = output_direction_index();
  int ngeom = number_geometry();

  const Array<double, 4>& surfacewf = lsoutputs.ts_surfacewf();
  int n_surf = surfacewf.extent(firstDim);
  jac_surf_param.resize(ngeom, n_surf, 1);
  for(int g = 0; g < ngeom; ++g)
    jac_surf_param(g, ra, 0) = surfacewf(ra, 0, g, didx);

  const Array<double, 5>& profilewf = lpoutputs.ts_profilewf();
  int n_jac = profilewf.extent(firstDim);
  int n_lay = profilewf.extent(secondDim);
  jac_atm.resize(ngeom, n_jac, n_lay, 1);
  for(int g = 0; g < ngeom; ++g)
    jac_atm(g, ra, ra, 0) = profilewf(ra, ra, 0, g, didx);

  // Thermal emission is not allowed with several geometries
  jac_surf_temp.resize(ngeom, 1);
  jac_surf_temp = 0;
  jac_atm_temp.resize(ngeom, 0, 1);
}
