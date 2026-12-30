#include "multiscatt_rt_driver.h"

#include "fp_serialize_support.h"
#include "fp_exception.h"
#include "old_constant.h"
#include "wgs84_constant.h"
#include "fe_disable_exception.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
// Largest single scattering albedo given to the RT. LIDORT rejects an input albedo above
// 1 - OMEGA_SMALLNUM (1e-8) as too close to 1, so the limit has to be below that. It is also kept as
// large as it can be: a smaller one discards real absorption in a weakly absorbing layer and makes
// the Jacobians with respect to a weak absorber disagree with the radiance.
const double SSA_LIMIT = 0.9999999;
}

template<class Archive>
void MultiScattRtDriver::serialize(Archive& ar, const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SpurrRtDriver) & FP_NVP_(surface_type) &
      FP_NVP_(do_multi_scatt_only) & FP_NVP_(pure_nadir);
  FP_SPLIT_SAVE_LOAD(ar, version);
}

template<class Archive>
void MultiScattRtDriver::save([[maybe_unused]] Archive& a,
                              [[maybe_unused]] const unsigned int version) const
{
  // Nothing more to do
}

template<class Archive>
void MultiScattRtDriver::load([[maybe_unused]] Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  // Nothing more to do
}

FP_IMPLEMENT(MultiScattRtDriver);

//=======================================================================
// MultiScattRtDriver
//=======================================================================

int MultiScattRtDriver::number_moment() const
{
  boost::shared_ptr<Spurr_Lps_Masters_Base> interface(rt_interface());

  if(!interface) {
    throw Exception("RT Interface not initialized");
  }
  return interface->modified_inputs_base()
      .modified_control_base()
      .ts_nmoments_input();
}

int MultiScattRtDriver::number_stream() const
{
  boost::shared_ptr<Spurr_Lps_Masters_Base> interface(rt_interface());

  if(!interface) {
    throw Exception("RT Interface not initialized");
  }

  return interface->fixed_inputs_base().fixed_control_base().ts_nstreams();
}

bool MultiScattRtDriver::do_thermal_scattering() const
{
  Spurr_Modified_Boolean_Base& mboolean_inputs =
      rt_interface()->modified_inputs_base().modified_boolean_base();

  return do_thermal_emission && !mboolean_inputs.ts_do_thermal_transonly();
}

// Stored only in the RT interface flags, which are serialized with it.
bool MultiScattRtDriver::downwelling() const
{
  return rt_interface()
      ->fixed_inputs_base()
      .fixed_boolean_base()
      .ts_do_dnwelling();
}

void MultiScattRtDriver::set_downwelling(bool do_downwelling)
{
  Spurr_Fixed_Boolean_Base& fboolean_inputs =
      rt_interface()->fixed_inputs_base().fixed_boolean_base();
  fboolean_inputs.ts_do_upwelling(!do_downwelling);
  fboolean_inputs.ts_do_dnwelling(do_downwelling);

  // Also move the output level now; callers such as SpurrRt only set up the
  // height grid when the altitudes change
  int nlayer =
      rt_interface()->fixed_inputs_base().fixed_control_base().ts_nlayers();
  Array<double, 1> user_levels(rt_interface()
                                   ->modified_inputs_base()
                                   .modified_uservalues_base()
                                   .ts_user_levels());
  user_levels(0) = do_downwelling ? nlayer : 0;
}

// The flags the sphericity functions set, and the ones setup_sphericity does,
// which depend on constructor arguments these functions change
std::vector<int> MultiScattRtDriver::settings() const
{
  const auto& fb = rt_interface()->fixed_inputs_base().fixed_boolean_base();
  const auto& mb =
      rt_interface()->modified_inputs_base().modified_boolean_base();
  const auto& fc = rt_interface()->fixed_inputs_base().fixed_control_base();
  return {
      downwelling(),           do_multi_scatt_only_,       pure_nadir_,
      fb.ts_do_fullrad_mode(), fb.ts_do_plane_parallel(),  mb.ts_do_focorr(),
      mb.ts_do_focorr_nadir(), mb.ts_do_focorr_outgoing(), fc.ts_nfinelayers()};
}

void MultiScattRtDriver::settings(const std::vector<int>& V)
{
  if(V.size() != 9) {
    Exception e;
    e << "The driver has 9 settings, but was given " << V.size();
    throw e;
  }
  auto& fb = rt_interface()->fixed_inputs_base().fixed_boolean_base();
  auto& mb = rt_interface()->modified_inputs_base().modified_boolean_base();
  auto& fc = rt_interface()->fixed_inputs_base().fixed_control_base();
  set_downwelling(V[0] != 0);
  do_multi_scatt_only_ = V[1] != 0;
  pure_nadir_ = V[2] != 0;
  fb.ts_do_fullrad_mode(V[3] != 0);
  fb.ts_do_plane_parallel(V[4] != 0);
  mb.ts_do_focorr(V[5] != 0);
  mb.ts_do_focorr_nadir(V[6] != 0);
  mb.ts_do_focorr_outgoing(V[7] != 0);
  fc.ts_nfinelayers(V[8]);
}

// Not the flags a calculation sets itself
std::vector<double> MultiScattRtDriver::fortran_settings() const
{
  const auto& mb =
      rt_interface()->modified_inputs_base().modified_boolean_base();
  const auto& mc =
      rt_interface()->modified_inputs_base().modified_chapman_base();
  const auto& fc = rt_interface()->fixed_inputs_base().fixed_control_base();
  auto d = [](bool B) { return B ? 1.0 : 0.0; };
  // Without scattering of the thermal emission a calculation sets these two
  const bool sets_scaling = rt_interface()
                                ->fixed_inputs_base()
                                .fixed_boolean_base()
                                .ts_do_thermal_emission() &&
                            mb.ts_do_thermal_transonly();
  return {d(mb.ts_do_rayleigh_only()),
          d(mb.ts_do_double_convtest()),
          d(!sets_scaling && mb.ts_do_deltam_scaling()),
          d(!sets_scaling && mb.ts_do_solution_saving()),
          d(mb.ts_do_bvp_telescoping()),
          d(mb.ts_do_refractive_geometry()),
          d(mb.ts_do_sscorr_truncation()),
          mc.ts_earth_radius(),
          fc.ts_fourier_accuracy(),
          fc.ts_asymtx_tolerance()};
}

void MultiScattRtDriver::notify_update(const RtAtmosphere& atm)
{
  SpurrBrdfType stype = atm.ground()->spurr_brdf_type();
  if(stype != surface_type()) {
    initialize_brdf(stype);
    set_number_surface_wfs();
  }
}

void MultiScattRtDriver::initialize_brdf(SpurrBrdfType surface_type)
{
  // Initialize BRDF data structure
  brdf_driver()->initialize_brdf_inputs(surface_type);
  surface_type_ = surface_type;
}

void MultiScattRtDriver::initialize_rt(int nstream, int nmoment,
                                       bool Do_solar_sources,
                                       bool Do_thermal_emission,
                                       bool Do_thermal_scattering)
{
  // Set up these references for convienence
  Spurr_Fixed_Boolean_Base& fboolean_inputs =
      rt_interface()->fixed_inputs_base().fixed_boolean_base();
  Spurr_Modified_Control_Base& mcontrol_inputs =
      rt_interface()->modified_inputs_base().modified_control_base();
  Spurr_Modified_Boolean_Base& mboolean_inputs =
      rt_interface()->modified_inputs_base().modified_boolean_base();

  Spurr_Fixed_Control_Base& fcontrol_inputs =
      rt_interface()->fixed_inputs_base().fixed_control_base();
  Spurr_Fixed_Sunrays_Base& fbeam_inputs =
      rt_interface()->fixed_inputs_base().fixed_sunrays_base();
  Spurr_Modified_Sunrays_Base& mbeam_inputs =
      rt_interface()->modified_inputs_base().modified_sunrays_base();
  Spurr_Modified_Chapman_Base& mchapman_inputs =
      rt_interface()->modified_inputs_base().modified_chapman_base();

  Spurr_Modified_Uservalues_Base& muser_inputs =
      rt_interface()->modified_inputs_base().modified_uservalues_base();
  Spurr_Fixed_Uservalues_Base& fuser_inputs =
      rt_interface()->fixed_inputs_base().fixed_uservalues_base();

  Spurr_Fixed_Lincontrol_Base& lincontrol =
      rt_interface()->fixed_lininputs_base().fixed_lincontrol_base();

  // Set values used for all calculations
  // Number of quadtature streams in the cosine half space
  fcontrol_inputs.ts_nstreams(nstream);

  // Number of Legendre expansion coefficients for the phase function
  mcontrol_inputs.ts_nmoments_input(nmoment);

  // Always use BRDF supplement, don't use specialized lambertian_albedo mode
  brdf_interface()->brdf_sup_inputs_base().bs_do_brdf_surface(true);

  // Flags for viewing mode
  fboolean_inputs.ts_do_upwelling(true);
  fboolean_inputs.ts_do_dnwelling(false);

  // Fourier azimuth series is examined twice for convergence
  mboolean_inputs.ts_do_double_convtest(true);

  // Do internal calculation of slanth path optical depths
  mboolean_inputs.ts_do_chapman_function(true);

  // In most instances this flag for delta-m scaling should be set
  mboolean_inputs.ts_do_deltam_scaling(true);

  // There will be output at a number of off-quadrature
  // zenith angles specified by the user, this is the normal case
  mboolean_inputs.ts_do_user_streams(true);
  brdf_interface()->brdf_sup_inputs_base().bs_do_user_streams(true);

  // Accuracy criterion for convergence of Fourier series in
  // relative azimuth. Set to recommended value.
  // Controls lidort_accuracy variable in LIDORT and vlidort_accuracy variable in VLIDORT
  fcontrol_inputs.ts_fourier_accuracy(1e-8);

  // New value in LIDORT 3.8.3 that if left at zero will cause floating point errors in asymtx
  fcontrol_inputs.ts_asymtx_tolerance(1e-20);

  // Beam source flux, same value used for all solar angles
  // Normally set to 1 for "sun-normalized" output
  fbeam_inputs.ts_flux_factor(1.0);

  // Enable solar sources calculations
  if(Do_solar_sources) {
    // Needed for atmospheric scattering of sunlight
    mboolean_inputs.ts_do_solar_sources(true);

    // Do internal calculation of slanth path optical depths
    // Only needed for solar sources
    mboolean_inputs.ts_do_chapman_function(true);

    // Enable solar sources in the BRDF driver
    brdf_interface()->brdf_sup_inputs_base().bs_do_solar_sources(true);
  }

  // Enable thermal emission calculation
  if(Do_thermal_emission) {
    fboolean_inputs.ts_do_thermal_emission(true);
    fboolean_inputs.ts_do_surface_emission(true);

    // Number of coefficients used in treatment of blackbody emissions in a layer
    // 1 implies constant within a layer
    // 2 implies a lineaer treatment
    fcontrol_inputs.ts_n_thermal_coeffs(2);

    // Enable solar sources in the BRDF driver
    brdf_interface()->brdf_sup_inputs_base().bs_do_surface_emission(true);

    // Set the transmittance-only flag explicitly for both cases. Only ever
    // setting it true (never false) left it at the interface default, which
    // could suppress thermal multiple scattering even when it was requested.
    mboolean_inputs.ts_do_thermal_transonly(!Do_thermal_scattering);
  }

  // Number of solar beams
  mbeam_inputs.ts_nbeams(1);

  // Earth's radius in km
  mchapman_inputs.ts_earth_radius(
      OldConstant::wgs84_a.convert(units::km).value);

  // Number of user-defined relative azimuth angles
  muser_inputs.ts_n_user_relazms(1);

  // Number of user-defined viewing zenith angles
  muser_inputs.ts_n_user_streams(1);

  // Number of vertical output levels
  fuser_inputs.ts_n_user_levels(1);

  // Flag for calculating profile Jacobians in layer n
  // Calculate jacobians for all layers
  Array<bool, 1> layer_jac_flag(lincontrol.ts_layer_vary_flag());
  layer_jac_flag = true;
  lincontrol.ts_layer_vary_flag(layer_jac_flag);

  set_number_surface_wfs();
}

/// The number of surface weighting functions needs to match the number set
/// in the BRDF structure
void MultiScattRtDriver::set_number_surface_wfs()
{
  rt_interface()
      ->fixed_lininputs_base()
      .fixed_lincontrol_base()
      .ts_n_surface_wfs(
          brdf_interface()->brdf_linsup_inputs_base().bs_n_surface_wfs());
}

/// Set up/reset sphericity mode which may be affected by
/// the current zenith viewing angle
void MultiScattRtDriver::setup_sphericity(
    [[maybe_unused]] blitz::Array<double, 1> zen, bool do_multi_scatt_only,
    bool pure_nadir)
{
  do_multi_scatt_only_ = do_multi_scatt_only;
  pure_nadir_ = pure_nadir;

  Spurr_Fixed_Boolean_Base& fboolean_inputs =
      rt_interface()->fixed_inputs_base().fixed_boolean_base();
  Spurr_Modified_Boolean_Base& mboolean_inputs =
      rt_interface()->modified_inputs_base().modified_boolean_base();
  Spurr_Fixed_Control_Base& fcontrol_inputs =
      rt_interface()->fixed_inputs_base().fixed_control_base();

  if(do_multi_scatt_only) {
    // Do not do full reflectance calculation if only multiple scattering needed
    // These flags should already be false, but just in case..

    // Only return diffuse multiple scattering component
    fboolean_inputs.ts_do_fullrad_mode(false);

    fboolean_inputs.ts_do_plane_parallel(false);

    // Also SS corr and plane-parallel flags are false
    mboolean_inputs.ts_do_focorr(false);
    mboolean_inputs.ts_do_focorr_nadir(false);
    mboolean_inputs.ts_do_focorr_outgoing(false);

  } else { // if not do multi_scatt_only
    // Do full SS + MS calculation and use LOS correction

    // Do a full reflectance calculation
    fboolean_inputs.ts_do_fullrad_mode(true);

    fboolean_inputs.ts_do_plane_parallel(false);

    // Pseudo-spherical + Line of Sight correction
    mboolean_inputs.ts_do_focorr_nadir(false);
    mboolean_inputs.ts_do_focorr_outgoing(true);

    // Thermal only: no FO correction. The FO direct-thermal code has no
    // blackbody Jacobians, so with it on the BB Jacobians would miss the
    // direct emission term; the discrete-ordinate solution includes it.
    // (Previously FO correction was left on with neither FO type selected
    // for thermal, which LIDORT rejects.)
    mboolean_inputs.ts_do_focorr(do_solar_sources);
    if(!do_solar_sources)
      mboolean_inputs.ts_do_focorr_outgoing(false);

    // Number of fine layers subdividing coarse layering
    // Only used during LOS correction
    fcontrol_inputs.ts_nfinelayers(4);
  }

  // Flag for controlling azimuth dependence in the output
  // LIDORT will complain if user zenith is 0 and this is not
  // set, when not using ss correction mode
  if(pure_nadir) {

    if(mboolean_inputs.ts_do_focorr_outgoing()) {
      // Use Pseudo-spherical correction instead for these small viewing zenith angles
      mboolean_inputs.ts_do_focorr_outgoing(false);
      mboolean_inputs.ts_do_focorr_nadir(true);
    }
  }
}

/// Set plane parallel sphericity
void MultiScattRtDriver::set_plane_parallel()
{
  Spurr_Modified_Boolean_Base& mboolean_inputs =
      rt_interface()->modified_inputs_base().modified_boolean_base();
  Spurr_Fixed_Boolean_Base& fboolean_inputs =
      rt_interface()->fixed_inputs_base().fixed_boolean_base();

  mboolean_inputs.ts_do_focorr(false);
  mboolean_inputs.ts_do_focorr_outgoing(false);
  mboolean_inputs.ts_do_focorr_nadir(false);
  fboolean_inputs.ts_do_plane_parallel(true);

  do_multi_scatt_only_ = true;
  pure_nadir_ = false;
}

/// Set pseudo spherical sphericity
void MultiScattRtDriver::set_pseudo_spherical()
{
  // Lidort may cause floating point exceptions when doing setup. This
  // is because it may copy garbage value, which are never used. By
  // chance the garbage values may cause a overflow. We
  // suspend floating point exceptions when doing setup
  FeDisableException disable_fp;

  Spurr_Modified_Boolean_Base& mboolean_inputs =
      rt_interface()->modified_inputs_base().modified_boolean_base();
  Spurr_Fixed_Boolean_Base& fboolean_inputs =
      rt_interface()->fixed_inputs_base().fixed_boolean_base();

  mboolean_inputs.ts_do_focorr(true);
  mboolean_inputs.ts_do_focorr_outgoing(false);
  mboolean_inputs.ts_do_focorr_nadir(true);
  fboolean_inputs.ts_do_plane_parallel(false);

  do_multi_scatt_only_ = false;
  pure_nadir_ = false;
}

/// Set plane parallel plus single scattering correction
void MultiScattRtDriver::set_plane_parallel_plus_ss_correction()
{
  Spurr_Modified_Boolean_Base& mboolean_inputs =
      rt_interface()->modified_inputs_base().modified_boolean_base();
  Spurr_Fixed_Boolean_Base& fboolean_inputs =
      rt_interface()->fixed_inputs_base().fixed_boolean_base();

  mboolean_inputs.ts_do_focorr(true);
  mboolean_inputs.ts_do_focorr_outgoing(false);
  mboolean_inputs.ts_do_focorr_nadir(true);
  fboolean_inputs.ts_do_plane_parallel(true);

  do_multi_scatt_only_ = false;
  pure_nadir_ = true;
}

/// Set line of sight mode
void MultiScattRtDriver::set_line_of_sight()
{
  Spurr_Modified_Boolean_Base& mboolean_inputs =
      rt_interface()->modified_inputs_base().modified_boolean_base();
  Spurr_Fixed_Boolean_Base& fboolean_inputs =
      rt_interface()->fixed_inputs_base().fixed_boolean_base();

  mboolean_inputs.ts_do_focorr(true);
  mboolean_inputs.ts_do_focorr_outgoing(true);
  mboolean_inputs.ts_do_focorr_nadir(false);
  fboolean_inputs.ts_do_plane_parallel(false);

  do_multi_scatt_only_ = false;
  pure_nadir_ = false;
}

void MultiScattRtDriver::setup_height_grid(
    const blitz::Array<double, 1>& in_height_grid)
{
  Spurr_Fixed_Chapman_Base& fchapman_inputs =
      rt_interface()->fixed_inputs_base().fixed_chapman_base();
  Spurr_Modified_Uservalues_Base& muser_inputs =
      rt_interface()->modified_inputs_base().modified_uservalues_base();

  Array<double, 1> rt_height_grid(fchapman_inputs.ts_height_grid());
  int nlayer = in_height_grid.extent(firstDim) - 1;
  // The RT's arrays are sized for the maximum it was built with
  int max_layer = rt_height_grid.rows() - 1;
  if(nlayer < 1 || nlayer > max_layer) {
    Exception e;
    e << "The height grid's number of layers " << nlayer << " is outside 1 to "
      << max_layer << " (the maximum the RT was built with)";
    throw e;
  }
  Range lay_range = Range(0, nlayer);
  rt_height_grid(lay_range) = in_height_grid;

  // Set GEOMETRY_SPECHEIGHT = HEIGHT_GRID(NLAYERS)
  muser_inputs.ts_geometry_specheight(rt_height_grid(nlayer));

  // Tell LIDORT number of layers
  Spurr_Fixed_Control_Base& fcontrol_inputs =
      rt_interface()->fixed_inputs_base().fixed_control_base();
  fcontrol_inputs.ts_nlayers(nlayer);

  // Single output level: TOA (0) for upwelling, BOA (nlayer) for downwelling
  Array<double, 1> user_levels(muser_inputs.ts_user_levels());
  user_levels(0) = downwelling() ? nlayer : 0;
}

void MultiScattRtDriver::setup_geometry(double sza, double azm, double zen)
{

  Spurr_Modified_Sunrays_Base& mbeam_inputs =
      rt_interface()->modified_inputs_base().modified_sunrays_base();
  Spurr_Modified_Uservalues_Base& muser_inputs =
      rt_interface()->modified_inputs_base().modified_uservalues_base();
  Spurr_Modified_Boolean_Base& mboolean_inputs =
      rt_interface()->modified_inputs_base().modified_boolean_base();

  // One solar angle, one viewing angle and one azimuth, the values set by
  // initialize_rt. Set again in case a multi-view geometry was set before.
  if(mboolean_inputs.ts_do_doublet_geometry()) {
    mboolean_inputs.ts_do_doublet_geometry(false);
    muser_inputs.ts_n_user_doublets(0);
  }
  mbeam_inputs.ts_nbeams(1);
  muser_inputs.ts_n_user_relazms(1);
  muser_inputs.ts_n_user_streams(1);

  // Solar zenith angles (degrees) [0,90]
  Array<double, 1> ld_sza(mbeam_inputs.ts_beam_szas());
  ld_sza(0) = sza;

  // User-defined relative angles (in degrees) for
  // off-quadrature output.
  Array<double, 1> ld_azm(muser_inputs.ts_user_relazms());
  ld_azm(0) = azm;

  // User-defined viewing zenith angles (in degrees) for
  // off quadrature output.
  Array<double, 1> ld_zen(muser_inputs.ts_user_angles_input());
  ld_zen(0) = zen;
}

//-----------------------------------------------------------------------
/// Set up the RT inputs for doublet geometry: each solar zenith angle in
/// Sza with each (relative azimuth, viewing zenith) pair in Azm and Zen.
/// The output geometry index is isza * zen.rows() + iview.
//-----------------------------------------------------------------------

void MultiScattRtDriver::setup_doublet_geometry(const Array<double, 1>& sza,
                                                const Array<double, 1>& azm,
                                                const Array<double, 1>& zen)
{
  Spurr_Modified_Sunrays_Base& mbeam_inputs =
      rt_interface()->modified_inputs_base().modified_sunrays_base();
  Spurr_Modified_Uservalues_Base& muser_inputs =
      rt_interface()->modified_inputs_base().modified_uservalues_base();
  Spurr_Modified_Boolean_Base& mboolean_inputs =
      rt_interface()->modified_inputs_base().modified_boolean_base();

  int nsza = sza.rows();
  int nview = zen.rows();
  if(azm.rows() != nview)
    throw Exception("azm and zen need to be the same size");
  if(nsza < 1 || nview < 1)
    throw Exception("Need at least one solar and one viewing geometry");

  Array<double, 1> ld_sza(mbeam_inputs.ts_beam_szas());
  Array<double, 1> ld_azm(muser_inputs.ts_user_relazms());
  Array<double, 1> ld_zen(muser_inputs.ts_user_angles_input());
  Array<double, 2> ld_doublets(muser_inputs.ts_user_doublets());
  if(nsza > ld_sza.rows() || nview > ld_zen.rows() || nview > ld_azm.rows() ||
     nview > ld_doublets.rows()) {
    Exception err;
    err << "The RT code has been compiled to allow at most " << ld_sza.rows()
        << " solar zenith angles and " << std::min(ld_zen.rows(), ld_azm.rows())
        << " viewing geometries. We are trying to use " << nsza << " and "
        << nview;
    throw err;
  }

  mboolean_inputs.ts_do_doublet_geometry(true);
  mbeam_inputs.ts_nbeams(nsza);
  muser_inputs.ts_n_user_doublets(nview);
  muser_inputs.ts_n_user_streams(nview);
  muser_inputs.ts_n_user_relazms(nview);
  for(int i = 0; i < nsza; ++i)
    ld_sza(i) = sza(i);
  for(int i = 0; i < nview; ++i) {
    ld_zen(i) = zen(i);
    ld_azm(i) = azm(i);
    ld_doublets(i, 0) = zen(i);
    ld_doublets(i, 1) = azm(i);
  }
}

//-----------------------------------------------------------------------
/// Number of geometries the RT code computes with the current inputs.
//-----------------------------------------------------------------------

int MultiScattRtDriver::number_geometry() const
{
  Spurr_Modified_Sunrays_Base& mbeam_inputs =
      rt_interface()->modified_inputs_base().modified_sunrays_base();
  Spurr_Modified_Uservalues_Base& muser_inputs =
      rt_interface()->modified_inputs_base().modified_uservalues_base();
  Spurr_Modified_Boolean_Base& mboolean_inputs =
      rt_interface()->modified_inputs_base().modified_boolean_base();
  if(mboolean_inputs.ts_do_doublet_geometry())
    return mbeam_inputs.ts_nbeams() * muser_inputs.ts_n_user_doublets();
  return mbeam_inputs.ts_nbeams() * muser_inputs.ts_n_user_streams() *
         muser_inputs.ts_n_user_relazms();
}

void MultiScattRtDriver::setup_thermal_inputs(
    double surface_bb, const blitz::Array<double, 1>& atmosphere_bb)
{
  Spurr_Fixed_Optical_Base& foptical_inputs =
      rt_interface()->fixed_inputs_base().fixed_optical_base();

  foptical_inputs.ts_surface_bb_input(surface_bb);

  // Thermal black body atmosphere inputs will be on levels instead of layers
  Range rlev(0, atmosphere_bb.extent(firstDim) - 1);
  Array<double, 1> thermal_bb_input(foptical_inputs.ts_thermal_bb_input());
  thermal_bb_input(rlev) = atmosphere_bb;
}

void MultiScattRtDriver::setup_optical_inputs(
    const blitz::Array<double, 1>& od, const blitz::Array<double, 1>& ssa,
    const blitz::Array<double, 3>& pf)
{
  check_optical_inputs(
      od, ssa, pf,
      rt_interface()->fixed_inputs_base().fixed_control_base().ts_nlayers(), 1);

  // Ranges for copying inputs to method
  Range rlay(0, od.extent(firstDim) - 1);

  // Convienence references
  Spurr_Fixed_Optical_Base& foptical_inputs =
      rt_interface()->fixed_inputs_base().fixed_optical_base();
  Spurr_Modified_Optical_Base& moptical_inputs =
      rt_interface()->modified_inputs_base().modified_optical_base();

  // Vertical optical depth thicness values for all layers and threads
  Array<double, 1> deltau(foptical_inputs.ts_deltau_vert_input());
  deltau(rlay) = od;

  // Single scattering albedos for all layers and threads
  Array<double, 1> omega(moptical_inputs.ts_omega_total_input());
  omega(rlay) = where(ssa > SSA_LIMIT, SSA_LIMIT, ssa);

  // This will be dependent on the RT model, VLIDORT uses the
  // third dimension of phase function moments for the stokes dimension
  setup_phase_function(pf);
}

void MultiScattRtDriver::clear_linear_inputs()
{
  Spurr_Modified_Lincontrol_Base& mlincontrol =
      rt_interface()->modified_lininputs_base().modified_lincontrol_base();

  // Flag for output of profile Jacobians
  mlincontrol.ts_do_profile_linearization(false);

  // Flag for output of surface Jacobians
  mlincontrol.ts_do_surface_linearization(false);

  // Blackbody Jacobians are enabled by setup_linear_inputs, turn them off too
  mlincontrol.ts_do_surface_lbbf(false);
  mlincontrol.ts_do_atmos_lbbf(false);
}

void MultiScattRtDriver::setup_linear_inputs(const ArrayAd<double, 1>& od,
                                             const ArrayAd<double, 1>& ssa,
                                             const ArrayAd<double, 3>& pf,
                                             bool do_surface_linearization)
{
  check_linear_inputs(od, ssa, pf);

  // This driver runs LIDORT or VLIDORT, so the messages don't name one
  if(od.number_variable() > rt_pars_->max_atmoswfs()) {
    Exception err;
    err << "The radiative transfer code has been compiled to allow a maximum "
           "of "
        << rt_pars_->max_atmoswfs()
        << " atmosphere derivatives to be calculated. We are trying to "
           "calculate "
        << od.number_variable() << " atmosphere derivatives";
    throw err;
  }

  Spurr_Fixed_Lincontrol_Base& lincontrol =
      rt_interface()->fixed_lininputs_base().fixed_lincontrol_base();
  Spurr_Modified_Lincontrol_Base& mlincontrol =
      rt_interface()->modified_lininputs_base().modified_lincontrol_base();
  Spurr_Fixed_Linoptical_Base& linoptical =
      rt_interface()->fixed_lininputs_base().fixed_linoptical_base();

  // Number of profile weighting functions in layer n
  int natm_jac = od.number_variable();

  // Check that we fit within the build of the RT code, before any input
  // is changed, so a throw leaves the linearization as it was
  if(linoptical.ts_l_deltau_vert_input().cols() < od.rows()) {
    Exception e;
    e << "The number of layers requested, " << od.rows()
      << ", exceeds the maximum " << linoptical.ts_l_deltau_vert_input().cols()
      << " of this build of the radiative transfer code (its maximum number\n"
      << "of layers would have to be increased and the code rebuilt).\n";
    throw e;
  }
  if(linoptical.ts_l_deltau_vert_input().rows() < natm_jac) {
    Exception e;
    e << "The number of jacobians requested, " << natm_jac
      << ", exceeds the maximum " << linoptical.ts_l_deltau_vert_input().rows()
      << " of this build of the radiative transfer code.\n"
      << "This number of jacobians is a function of the number of aerosols\n"
      << "in your state vector, so you can reduce the number of aerosols\n"
      << "(or increase its maximum number of atmosphere weighting functions\n"
      << "and rebuild).\n";
    throw e;
  }

  Array<int, 1> layer_jac_number(lincontrol.ts_layer_vary_number());
  layer_jac_number = natm_jac;

  // Ranges for copying inputs to method
  Range rlay(0, od.rows() - 1); // number of layers
  Range rjac(0, natm_jac - 1);

  // Flag for output of profile Jacobians
  // Unlikely we won't need these
  mlincontrol.ts_do_profile_linearization(true);

  // Flag for output of surface Jacobians
  // Certainly wouldn't need this if not retrieving ground
  mlincontrol.ts_do_surface_linearization(do_surface_linearization);

  // Enable surface black body jacobian when thermal emission is enabled
  mlincontrol.ts_do_surface_lbbf(do_thermal_emission);

  // Enable atmosphere black body jacobian when thermal emission is enabled
  mlincontrol.ts_do_atmos_lbbf(do_thermal_emission);

  // Setup optical linear inputs
  // LIDORT expects the following:
  // l_deltau = xi/tau * dtau/dxi
  // l_omega = xi/omega * domega/dxi
  // ... etc
  // The driver is handed dtau/dxi, domega/dxi ... etc
  // Where it is normally set up for xi being taug, taur, taua[0], taua[1]...
  //
  // LIDORT returns to us:
  // xi * dI/dxi
  // Therefore you will notice that by not multiplying dtau/dxi by xi and only
  // dividing by xi, we are cancelling out the xi in the result and hence
  // the driver really return dI/dxi
  Array<double, 2> l_deltau(linoptical.ts_l_deltau_vert_input()(rjac, rlay));
  Array<double, 2> l_omega(linoptical.ts_l_omega_total_input()(rjac, rlay));

  // Transpose these to match dimensions used internally
  l_deltau.transposeSelf(secondDim, firstDim);
  l_omega.transposeSelf(secondDim, firstDim);

  // Note that LIDORT does *not* take l_deltau etc. Rather it takes
  // what it calls "normalized derivative inputs". So for an optical
  // quantity like taug wrt to tau, this would be taug / tau *
  // dtau/dtaug.
  //
  // It then returns a normalized jacobian, which for taug would be
  // taug * d I /dtaug.
  //
  // Note that we actually leave out one of these factors, because it
  // effectively cancels out. We pass in 1 / tau * dtau / dtaug and
  // get back d I / dtaug.

  firstIndex i1;
  secondIndex i2;
  l_deltau = where(od.value()(i1) != 0, od.jacobian() / od.value()(i1), 0.0);

  Array<double, 1> ssa_limit(ssa.rows());
  ssa_limit = where(ssa.value() > SSA_LIMIT, SSA_LIMIT, ssa.value());
  l_omega = where(ssa_limit(i1) != 0, ssa.jacobian() / ssa_limit(i1), 0.0);

  // This will be dependent on the RT model, VLIDORT uses the
  // third dimension of phase function moments for the stokes dimension
  setup_linear_phase_function(pf);
}

void MultiScattRtDriver::calculate_rt() const
{
  // Must copy current BRDF supplement outputs into datastructures used by LIDORT
  copy_brdf_sup_outputs();

  // Call LIDORT for calculations
  rt_interface()->run(false);
}
