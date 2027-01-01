#include "twostream_driver.h"

#include <algorithm>
#include <utility>
#include "fp_serialize_support.h"
#include "old_constant.h"
#include "wgs84_constant.h"
#include "ground.h"
#include "spurr_brdf_types.h"
#include "lidort_interface_types.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
// Largest single scattering albedo given to 2stream, the same limit as for LIDORT (see
// MultiScattRtDriver).
const double SSA_LIMIT = 0.9999999;
}

namespace {
// Where the beam's secant (or a viewing one) is almost a layer's eigenvalue
// the closed formulas lose their digits, the Jacobian's all of them. Closer
// than taylor_small 2stream uses a series of this order. With 0 and 0, what
// the interface starts with, it never does.
void set_taylor_limits(Twostream_Lps_Master& Interface)
{
  Interface.taylor_order(3);
  Interface.taylor_small(1e-4);
}
}

template<class Archive>
void TwostreamBrdfDriver::serialize(Archive& ar, const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SpurrBrdfDriver) & FP_NVP_(twostream_brdf);
  FP_SPLIT_SAVE_LOAD(ar, version);
}

template<class Archive>
void TwostreamBrdfDriver::save(
    [[maybe_unused]] Archive& a,
    [[maybe_unused]] const unsigned int version) const
{
  // Nothing more to do
}
template<class Archive>
void TwostreamBrdfDriver::load([[maybe_unused]] Archive& ar,
                               [[maybe_unused]] const unsigned int version)
{
  brdf_params.reference(twostream_brdf_->brdf_parameters());
  brdf_factors.reference(twostream_brdf_->brdf_factors());
}

template<class Archive>
void TwostreamRtDriver::serialize(Archive& ar, const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SpurrRtDriver) & FP_NVP_(surface_type) &
      FP_NVP_(do_fullquadrature) & FP_NVP_(twostream_interface);
  FP_SPLIT_SAVE_LOAD(ar, version);
}

template<class Archive>
void TwostreamRtDriver::save([[maybe_unused]] Archive& a,
                             [[maybe_unused]] const unsigned int version) const
{
  // Nothing more to do
}
template<class Archive>
void TwostreamRtDriver::load([[maybe_unused]] Archive& ar,
                             [[maybe_unused]] const unsigned int version)
{
  // Archives from before the limits were set have 0
  if(twostream_interface_->taylor_small() == 0)
    set_taylor_limits(*twostream_interface_);

  // Link twostream interface brdf inputs to brdf interface
  twostream_interface_->brdf_f_0().reference(brdf_interface()->brdf_f_0());
  twostream_interface_->brdf_f().reference(brdf_interface()->brdf_f());
  twostream_interface_->ubrdf_f().reference(brdf_interface()->ubrdf_f());

  twostream_interface_->ls_brdf_f_0().reference(
      brdf_interface()->ls_brdf_f_0());
  twostream_interface_->ls_brdf_f().reference(brdf_interface()->ls_brdf_f());
  twostream_interface_->ls_ubrdf_f().reference(brdf_interface()->ls_ubrdf_f());

  if(do_thermal_emission) {
    twostream_interface_->ls_emissivity().reference(
        brdf_interface()->ls_emissivity());
  }
}

FP_IMPLEMENT(TwostreamBrdfDriver);
FP_IMPLEMENT(TwostreamRtDriver);

//-----------------------------------------------------------------------
/// Initialize Twostream BRDF interface
//-----------------------------------------------------------------------

TwostreamBrdfDriver::TwostreamBrdfDriver(
    [[maybe_unused]] SpurrBrdfType surface_type)
{
  int nbeams = 1;
  int n_user_streams = 1;

  // Number of quadtrature streams for BRDF calculation
  // Use value consistent with LIDORT
  int nstreams_brdf = 50;

  Lidort_Pars lid_pars = Lidort_Pars::instance();

  twostream_brdf_.reset(new Twostream_Ls_Brdf_Supplement(
      lid_pars.maxbeams(), lid_pars.max_user_streams(),
      lid_pars.max_user_obsgeoms(), lid_pars.maxstreams_brdf(),
      lid_pars.max_brdf_kernels(), lid_pars.max_brdf_parameters(),
      lid_pars.max_surfacewfs(), nbeams, n_user_streams, nstreams_brdf));

  brdf_params.reference(twostream_brdf_->brdf_parameters());
  brdf_factors.reference(twostream_brdf_->brdf_factors());
}

void TwostreamBrdfDriver::setup_geometry(double sza,
                                         [[maybe_unused]] double azm,
                                         double zen)
{
  // One solar angle and one viewing angle, the values set by the
  // constructor. 2stream changes these in observation geometry mode, so set
  // them again in case a multi-view geometry was set up before.
  twostream_brdf_->do_user_obsgeoms(false);
  twostream_brdf_->n_user_obsgeoms(0);
  twostream_brdf_->nbeams(1);
  twostream_brdf_->n_user_streams(1);

  // Solar zenith angles (degrees) [0,90]
  Array<double, 1> beam_szas(twostream_brdf_->beam_szas());
  beam_szas(0) = sza;

  // Viewing zenith angle (degrees)
  Array<double, 1> user_angles(twostream_brdf_->user_angles());
  user_angles(0) = zen;
}

//-----------------------------------------------------------------------
/// Number of triplets that 2stream can hold in observation geometry mode.
/// In this mode it sets the number of solar beams, viewing angles and
/// relative azimuths all to the number of triplets, so each of those
/// dimensions limits it, and 2stream itself checks only the number of
/// observation geometries.
//-----------------------------------------------------------------------

namespace {
int twostream_max_triplets(int max_beams, int max_user_streams,
                           int max_user_relazms, int max_obsgeoms)
{
  return std::min(
      {max_beams, max_user_streams, max_user_relazms, max_obsgeoms});
}
}

//-----------------------------------------------------------------------
/// Set up the surface for several geometries: each solar zenith angle in
/// sza with each (azm, zen) pair, as observation geometry triplets with
/// the solar angle varying slowest.
//-----------------------------------------------------------------------

void TwostreamBrdfDriver::setup_multi_view_geometry(const Array<double, 1>& sza,
                                                    const Array<double, 1>& azm,
                                                    const Array<double, 1>& zen)
{
  int nsza = sza.rows();
  int nview = zen.rows();
  if(azm.rows() != nview)
    throw Exception("azm and zen need to be the same size");
  if(nsza < 1 || nview < 1)
    throw Exception("Need at least one solar and one viewing geometry");
  int ntrip = nsza * nview;
  int maxn = twostream_max_triplets(twostream_brdf_->maxbeams(),
                                    twostream_brdf_->max_user_streams(),
                                    twostream_brdf_->max_user_obsgeoms(),
                                    twostream_brdf_->max_user_obsgeoms());
  if(ntrip > maxn) {
    Exception err;
    err << "2stream has been compiled to allow at most " << maxn
        << " geometries in one call. We are trying to use " << ntrip;
    throw err;
  }
  Array<double, 2> obs(twostream_brdf_->user_obsgeoms());
  for(int i = 0; i < nsza; ++i)
    for(int v = 0; v < nview; ++v) {
      int g = i * nview + v;
      obs(g, 0) = sza(i);
      obs(g, 1) = zen(v);
      obs(g, 2) = azm(v);
    }
  twostream_brdf_->do_user_obsgeoms(true);
  twostream_brdf_->n_user_obsgeoms(ntrip);
}

void TwostreamBrdfDriver::calculate_brdf() const
{
  twostream_brdf_->run();
}

int TwostreamBrdfDriver::n_brdf_kernels() const
{
  return twostream_brdf_->n_brdf_kernels();
}

void TwostreamBrdfDriver::n_brdf_kernels(int n_kernels)
{
  twostream_brdf_->n_brdf_kernels(n_kernels);
}

int TwostreamBrdfDriver::n_kernel_factor_wfs() const
{
  return twostream_brdf_->n_kernel_factor_wfs();
}

void TwostreamBrdfDriver::n_kernel_factor_wfs([[maybe_unused]] int n_factors)
{
  // Do not really set this, twostream calculates this internally
  // It adds to the passed in value, so book keeping values
  // will occur if this is non-zero
  //twostream_brdf_->n_kernel_factor_wfs(n_factors);
}

int TwostreamBrdfDriver::n_kernel_params_wfs() const
{
  return twostream_brdf_->n_kernel_params_wfs();
}

void TwostreamBrdfDriver::n_kernel_params_wfs([[maybe_unused]] int n_params)
{
  // Do not really set this, twostream calculates this internally
  // It adds to the passed in value, so book keeping values
  // will occur if this is non-zero
  //twostream_brdf_->n_kernel_params_wfs(n_params);
}

int TwostreamBrdfDriver::n_surface_wfs() const
{
  return twostream_brdf_->n_surface_wfs();
}

void TwostreamBrdfDriver::n_surface_wfs([[maybe_unused]] int n_wfs)
{
  // Do not really set this, twostream calculates this internally
  // It adds to the passed in value, so book keeping values
  // will occur if this is non-zero
  //twostream_brdf_->n_surface_wfs(n_wfs);
}

bool TwostreamBrdfDriver::do_kparams_derivs(int kernel_index) const
{
  range_check(kernel_index, 0, twostream_brdf_->do_kparams_derivs().rows());
  return twostream_brdf_->do_kparams_derivs()(kernel_index);
}

void TwostreamBrdfDriver::do_kparams_derivs([[maybe_unused]] int kernel_index,
                                            [[maybe_unused]] bool do_kparams)
{
  // Do not really set this, twostream calculates this internally
  // It adds to the passed in value, so book keeping values
  // will occur if this is non-zero
  //Array<bool, 1> ts_do_kparams_derivs(twostream_brdf_->do_kparams_derivs());
  //ts_do_kparams_derivs(kernel_index) = do_kparams;
  //twostream_brdf_->do_kparams_derivs(ts_do_kparams_derivs);
}

bool TwostreamBrdfDriver::do_shadow_effect() const
{
  return twostream_brdf_->do_shadow_effect();
}

void TwostreamBrdfDriver::do_shadow_effect(bool do_shadow) const
{
  twostream_brdf_->do_shadow_effect(do_shadow);
}

void TwostreamBrdfDriver::initialize_kernel_parameters(
    int kernel_index, SpurrBrdfType which_brdf, bool lambertian_flag,
    int n_brdf_parameters, bool do_factor_wfs,
    const blitz::Array<bool, 1>& do_params_wfs)
{
  Array<int, 1> ts_which_brdf(twostream_brdf_->which_brdf());
  ts_which_brdf(kernel_index) = std::to_underlying(which_brdf);

  Array<bool, 1> ts_lambertian_flag = twostream_brdf_->lambertian_kernel_flag();
  ts_lambertian_flag(kernel_index) = lambertian_flag;
  twostream_brdf_->lambertian_kernel_flag(ts_lambertian_flag);

  Array<int, 1> ts_n_brdf_parameters(twostream_brdf_->n_brdf_parameters());
  ts_n_brdf_parameters(kernel_index) = n_brdf_parameters;

  Array<bool, 1> ts_do_factor_wfs(twostream_brdf_->do_kernel_factor_wfs());
  ts_do_factor_wfs(kernel_index) = do_factor_wfs;
  twostream_brdf_->do_kernel_factor_wfs(ts_do_factor_wfs);

  Array<bool, 2> ts_do_params_wfs(twostream_brdf_->do_kernel_params_wfs());
  ts_do_params_wfs(kernel_index, Range(0, do_params_wfs.rows() - 1)) =
      do_params_wfs;
  twostream_brdf_->do_kernel_params_wfs(ts_do_params_wfs);
}

//=======================================================================
/// TwostreamRtDriver
/// Sizes of layers, and number of jacobians must be set up in construtor
/// as seen in signature.
/// Use do_fullquadratures = false only for comparison against LIDORT
//=======================================================================

TwostreamRtDriver::TwostreamRtDriver(int nlayers, SpurrBrdfType surface_type,
                                     bool do_fullquadrature, bool do_solar,
                                     bool do_thermal)
  : SpurrRtDriver(do_solar, do_thermal), surface_type_(surface_type),
    do_fullquadrature_(do_fullquadrature)
{
  // 2stream's arrays are sized for the maximum it was built with
  int max_layer = Lidort_Pars::instance().maxlayers();
  if(nlayers < 1 || nlayers > max_layer) {
    Exception e;
    e << "TwostreamRtDriver: the number of layers " << nlayers
      << " is outside 1 to " << max_layer
      << " (the maximum 2stream was built with)";
    throw e;
  }
  brdf_driver_.reset(new TwostreamBrdfDriver(surface_type_));

  int nbeams = 1;
  int n_user_streams = 1;
  int n_user_relazms = 1;

  int n_geometries = nbeams * n_user_streams * n_user_relazms;
  int ntotal = 2 * nlayers;

  double earth_radius = OldConstant::wgs84_a.convert(units::km).value;

  Lidort_Pars lid_pars = Lidort_Pars::instance();

  twostream_interface_.reset(new Twostream_Lps_Master(
      lid_pars.maxlayers(), lid_pars.maxtotal(), lid_pars.max_messages(),
      lid_pars.maxbeams(), lid_pars.max_geometries(),
      lid_pars.max_user_streams(), lid_pars.max_user_relazms(),
      lid_pars.max_user_obsgeoms(), lid_pars.max_atmoswfs(),
      lid_pars.max_surfacewfs(), lid_pars.max_sleavewfs(), nlayers, ntotal,
      n_user_streams, n_user_relazms, nbeams, earth_radius, n_geometries));

  // Initialize BRDF data structure
  brdf_driver_->initialize_brdf_inputs(surface_type_);

  initialize_rt();
}

void TwostreamRtDriver::initialize_rt()
{

  // Set a value or divide by zeros will occur
  twostream_interface_->bvpscalefactor(1.0);

  set_taylor_limits(*twostream_interface_);

  // 2stream guide says this:
  // For scattering applications, should be set to 0.5
  // For thermal applications, should be set to sqrt(1/3)
  if(do_fullquadrature_)
    twostream_interface_->stream_value(sqrt(1.0e0 / 3.0e0));
  else
    twostream_interface_->stream_value(0.5e0);

  // Set stream value for BRDF interface to the same value used by 2stream interface
  brdf_interface()->stream_value(twostream_interface_->stream_value());

  // Always usr BRDF supplement, even for lambertian albedo
  twostream_interface_->do_brdf_surface(true);

  // Flags for viewing mode
  twostream_interface_->do_upwelling(true);
  twostream_interface_->do_dnwelling(false);

  // delta-m scaling should always be set otherwise results will be unphysical
  twostream_interface_->do_d2s_scaling(true);

  // Beam source flux, same value used for all solar angles
  // Normally set to 1 for "sun-normalized" output
  twostream_interface_->flux_factor(1.0);

  // Enable solar sources for RT & BRDF
  if(do_solar_sources) {
    twostream_interface_->do_solar_sources(true);

    brdf_interface()->do_solar_sources(true);
  }

  // Setup thermal emission calculation for RT and BRDF
  if(do_thermal_emission) {
    twostream_interface_->do_thermal_emission(true);
    twostream_interface_->do_surface_emission(true);

    brdf_interface()->do_surface_emission(true);
  }

  // Flag for calculating profile Jacobians in layer n
  // Calculate jacobians for all layers
  Array<bool, 1> layer_jac_flag(twostream_interface_->layer_vary_flag());
  layer_jac_flag = true;
  twostream_interface_->layer_vary_flag(layer_jac_flag);

  // Link twostream interface brdf inputs to brdf interface
  twostream_interface_->brdf_f_0().reference(brdf_interface()->brdf_f_0());
  twostream_interface_->brdf_f().reference(brdf_interface()->brdf_f());
  twostream_interface_->ubrdf_f().reference(brdf_interface()->ubrdf_f());

  twostream_interface_->ls_brdf_f_0().reference(
      brdf_interface()->ls_brdf_f_0());
  twostream_interface_->ls_brdf_f().reference(brdf_interface()->ls_brdf_f());
  twostream_interface_->ls_ubrdf_f().reference(brdf_interface()->ls_ubrdf_f());

  if(do_thermal_emission) {
    twostream_interface_->ls_emissivity().reference(
        brdf_interface()->ls_emissivity());
  }
}

void TwostreamRtDriver::setup_height_grid(
    const blitz::Array<double, 1>& in_height_grid)
{

  int nlayers = in_height_grid.rows() - 1;

  // Make sure incoming height grid is compatible with initialized size
  if(twostream_interface_->nlayers() != nlayers)
    throw Exception("TwostreamDriver does not support the number of layers "
                    "changing during the retrieval.");

  // Set only the layers being used
  Array<double, 1> ts_height_grid(twostream_interface_->height_grid());
  ts_height_grid(Range(0, nlayers)) = in_height_grid;
}

void TwostreamRtDriver::setup_geometry(double sza, double azm, double zen)
{
  // One solar angle, one viewing angle and one azimuth, the values set by
  // the constructor. 2stream changes these in observation geometry mode, so
  // set them again in case a multi-view geometry was set up before.
  twostream_interface_->do_user_obsgeoms(false);
  twostream_interface_->n_user_obsgeoms(0);
  twostream_interface_->nbeams(1);
  twostream_interface_->n_user_streams(1);
  twostream_interface_->n_user_relazms(1);

  // Solar zenith angles (degrees) [0,90]
  Array<double, 1> ts_sza(twostream_interface_->beam_szas());
  ts_sza(0) = sza;

  // User-defined relative angles (in degrees) for
  // off-quadrature output.
  Array<double, 1> ts_azm(twostream_interface_->user_relazms());
  ts_azm(0) = azm;

  // User-defined viewing zenith angles (in degrees) for
  // off quadrature output.
  Array<double, 1> ts_zen(twostream_interface_->user_angles());
  ts_zen(0) = zen;
}

//-----------------------------------------------------------------------
/// Compute several viewing geometries sharing one atmosphere in one 2stream
/// call, using its observation geometry mode: each solar zenith angle in
/// sza with each (azm, zen) pair is a triplet, ordered with the solar angle
/// varying slowest. Each triplet is a solar beam of its own, so less is
/// shared between the geometries than in the doublet mode of LIDORT and
/// VLIDORT. 2stream sets the number of solar beams, viewing angles and
/// azimuths all to the number of triplets in this mode, so each of those
/// maxima limits it. Thermal emission is not included.
//-----------------------------------------------------------------------

void TwostreamRtDriver::setup_multi_view_geometry(const Array<double, 1>& sza,
                                                  const Array<double, 1>& azm,
                                                  const Array<double, 1>& zen)
{
  if(do_thermal_emission)
    throw Exception("2stream multi-view calls do not include thermal emission");
  int nsza = sza.rows();
  int nview = zen.rows();
  if(azm.rows() != nview)
    throw Exception("azm and zen need to be the same size");
  if(nsza < 1 || nview < 1)
    throw Exception("Need at least one solar and one viewing geometry");
  int ntrip = nsza * nview;
  int maxn = twostream_max_triplets(twostream_interface_->maxbeams(),
                                    twostream_interface_->max_user_streams(),
                                    twostream_interface_->max_user_relazms(),
                                    twostream_interface_->max_user_obsgeoms());
  if(ntrip > maxn) {
    Exception err;
    err << "2stream has been compiled to allow at most " << maxn
        << " geometries in one call. We are trying to use " << ntrip;
    throw err;
  }
  twostream_brdf_driver()->setup_multi_view_geometry(sza, azm, zen);
  Array<double, 2> obs(twostream_interface_->user_obsgeoms());
  for(int i = 0; i < nsza; ++i)
    for(int v = 0; v < nview; ++v) {
      int g = i * nview + v;
      obs(g, 0) = sza(i);
      obs(g, 1) = zen(v);
      obs(g, 2) = azm(v);
    }
  twostream_interface_->do_user_obsgeoms(true);
  twostream_interface_->n_user_obsgeoms(ntrip);
}

int TwostreamRtDriver::number_geometry() const
{
  return twostream_interface_->do_user_obsgeoms()
             ? twostream_interface_->n_user_obsgeoms()
             : 1;
}

const Array<double, 2> TwostreamRtDriver::get_multi_view_intensity() const
{
  int ngeom = number_geometry();
  Array<double, 2> intensity(ngeom, 1);
  for(int g = 0; g < ngeom; ++g)
    intensity(g, 0) = twostream_interface_->intensity_toa()(g);
  return intensity;
}

void TwostreamRtDriver::copy_multi_view_jacobians(
    Array<double, 4>& jac_atm, Array<double, 3>& jac_surf_param,
    Array<double, 2>& jac_surf_temp, Array<double, 3>& jac_atm_temp) const
{
  Range ra(Range::all());
  int ngeom = number_geometry();

  // profilewf_toa is (geometry, layer, jacobian); the RT drivers return
  // (jacobian, layer)
  Array<double, 3> profilewf(twostream_interface_->profilewf_toa());
  int n_lay = profilewf.extent(secondDim);
  int n_jac = profilewf.extent(thirdDim);
  jac_atm.resize(ngeom, n_jac, n_lay, 1);
  for(int g = 0; g < ngeom; ++g)
    for(int j = 0; j < n_jac; ++j)
      for(int l = 0; l < n_lay; ++l)
        jac_atm(g, j, l, 0) = profilewf(g, l, j);

  Array<double, 2> surfacewf(twostream_interface_->surfacewf_toa());
  int n_surf = surfacewf.extent(secondDim);
  jac_surf_param.resize(ngeom, n_surf, 1);
  for(int g = 0; g < ngeom; ++g)
    jac_surf_param(g, ra, 0) = surfacewf(g, ra);

  // Thermal emission is not included
  jac_surf_temp.resize(ngeom, 1);
  jac_surf_temp = 0;
  jac_atm_temp.resize(ngeom, 0, 1);
}

void TwostreamRtDriver::setup_thermal_inputs(
    double surface_bb, const blitz::Array<double, 1>& atmosphere_bb)
{
  twostream_interface_->surfbb(surface_bb);

  // Thermal black body atmosphere inputs will be on levels instead of layers
  Range rlev(0, atmosphere_bb.extent(firstDim) - 1);
  Array<double, 1> thermal_bb_input(twostream_interface_->thermal_bb_input());
  thermal_bb_input(rlev) = atmosphere_bb;
}

void TwostreamRtDriver::setup_optical_inputs(const blitz::Array<double, 1>& od,
                                             const blitz::Array<double, 1>& ssa,
                                             const blitz::Array<double, 3>& pf)
{
  check_optical_inputs(od, ssa, pf, twostream_interface_->nlayers(), 3);

  // Ranges for copying inputs to method
  Range rlay(0, od.extent(firstDim) - 1);

  // Vertical optical depth thickness values for all layers
  Array<double, 1> deltau(twostream_interface_->deltau_input());
  deltau(rlay) = od;

  // Single scattering albedos for all layers
  Array<double, 1> omega(twostream_interface_->omega_input());
  omega(rlay) = where(ssa > SSA_LIMIT, SSA_LIMIT, ssa);

  // Assymetry factor
  // Equal to one third of the first phase function moment
  Array<double, 1> asymm_input(twostream_interface_->asymm_input());
  asymm_input(rlay) = pf(1, rlay, 0) / 3.0;

  // Delta-m scaling factor for 2-stream
  // Equal to one fifth of the second  phase function moment
  if(twostream_interface_->do_d2s_scaling()) {
    Array<double, 1> d2s_scaling(twostream_interface_->d2s_scaling());
    d2s_scaling(rlay) = pf(2, rlay, 0) / 5.0;
  }
}

void TwostreamRtDriver::clear_linear_inputs()
{
  // Disable wfs for both types supported
  twostream_interface_->do_profile_wfs(false);
  twostream_interface_->do_surface_wfs(false);
}

void TwostreamRtDriver::setup_linear_inputs(const ArrayAd<double, 1>& od,
                                            const ArrayAd<double, 1>& ssa,
                                            const ArrayAd<double, 3>& pf,
                                            bool do_surface_linearization)
{
  check_linear_inputs(od, ssa, pf);

  // Number of profile weighting functions in layer n
  int natm_jac = od.number_variable();

  // Check that we fit within the 2stream setup, before any input is
  // changed, so a throw leaves the linearization as it was
  if(twostream_interface_->l_deltau_input().rows() < od.rows()) {
    Exception e;
    e << "The number of layers requested, " << od.rows()
      << ", exceeds the maximum "
      << twostream_interface_->l_deltau_input().rows()
      << " this 2stream driver was set up for.\n";
    throw e;
  }
  if(twostream_interface_->l_deltau_input().cols() < natm_jac) {
    Exception e;
    e << "The number of jacobians requested, " << natm_jac
      << ", exceeds the maximum "
      << twostream_interface_->l_deltau_input().cols()
      << " of this build of 2stream.\n"
      << "This number of jacobians is a function of the number of aerosols\n"
      << "in your state vector, so you can reduce the number of aerosols\n"
      << "(or increase its maximum number of atmosphere weighting functions\n"
      << "and rebuild).\n";
    throw e;
  }

  Array<int, 1> layer_jac_number(twostream_interface_->layer_vary_number());
  layer_jac_number = natm_jac;

  // Ranges for copying inputs to method
  Range rlay(0, od.rows() - 1); // number of layers
  Range rjac(0, natm_jac - 1);
  Range all(Range::all());

  // Flag for output of profile Jacobians
  // Unlikely we won't need these
  twostream_interface_->do_profile_wfs(true);

  // Needs to match the number set in the BRDF structure
  twostream_interface_->n_surface_wfs(brdf_driver_->n_surface_wfs());

  // Flag for output of surface Jacobians
  // Certainly wouldn't need this if not retrieving ground
  twostream_interface_->do_surface_wfs(do_surface_linearization);

  // Setup optical linear inputs
  Array<double, 2> l_deltau(twostream_interface_->l_deltau_input()(rlay, rjac));
  Array<double, 2> l_omega(twostream_interface_->l_omega_input()(rlay, rjac));
  Array<double, 2> l_asymm_input(
      twostream_interface_->l_asymm_input()(rlay, rjac));
  Array<double, 2> l_d2s_scaling(
      twostream_interface_->l_d2s_scaling()(rlay, rjac));

  l_deltau = od.jacobian();
  l_omega = ssa.jacobian();

  l_asymm_input = pf.jacobian()(1, all, 0, all) / 3.0;
  l_d2s_scaling = pf.jacobian()(2, all, 0, all) / 5.0;
}

void TwostreamRtDriver::calculate_rt() const
{
  // The BRDF module's emissivity, copied here because the surface may be set
  // up before or after the thermal inputs. (ls_emissivity is shared.)
  if(do_thermal_emission)
    twostream_interface_->emissivity(brdf_interface()->emissivity());

  twostream_interface_->run();

  //  Exception handling
  if(twostream_interface_->status_inputcheck() == 1) {
    stringstream err_msg;
    err_msg << "TwostreamInterace input check failed:" << '\n';
    for(int k = 0; k < twostream_interface_->c_nmessages(); k++) {
      err_msg << " - Message # " << k << ": "
              << twostream_interface_->c_messages()[static_cast<std::size_t>(k)]
              << '\n'
              << " - Action  # " << k << ": "
              << twostream_interface_->c_actions()[static_cast<std::size_t>(k)]
              << '\n';
    }
    throw Exception(err_msg.str());
  }
  if(twostream_interface_->status_execution() == 1) {
    stringstream err_msg;
    err_msg << "TwostreamInterace execution failed:" << '\n'
            << twostream_interface_->e_message() << '\n'
            << twostream_interface_->e_trace_1() << '\n'
            << twostream_interface_->e_trace_2() << '\n';
    throw Exception(err_msg.str());
  }
}

const Array<double, 1> TwostreamRtDriver::get_intensity() const
{
  Array<double, 1> intensity(1);
  intensity(0) = twostream_interface_->intensity_toa()(0);
  return intensity;
}

void TwostreamRtDriver::copy_jacobians(
    blitz::Array<double, 3>& jac_atm, blitz::Array<double, 2>& jac_surf_param,
    Array<double, 1>& jac_surf_temp,
    blitz::Array<double, 2>& jac_atm_temp) const
{
  // Copy out jacobian values
  Range ra(Range::all());

  Array<double, 2> jac_atm_interface(
      twostream_interface_->profilewf_toa()(0, ra, ra));
  jac_atm_interface.transposeSelf(secondDim,
                                  firstDim); // swap to same ordering as lidort
  jac_atm.resize(jac_atm_interface.rows(), jac_atm_interface.cols(), 1);
  jac_atm(ra, ra, 0) = jac_atm_interface;

  Array<double, 1> jac_surf_param_interface(
      twostream_interface_->surfacewf_toa()(0, ra));
  jac_surf_param.resize(jac_surf_param_interface.rows(), 1);
  jac_surf_param(ra, 0) = jac_surf_param_interface;

  // Blackbody Jacobians. 2stream doesn't provide them, but its radiance is
  // linear in the blackbody inputs (with a constant, the solar part), so
  // evaluate it for unit blackbody inputs without the other weighting
  // functions, then restore the inputs and outputs, as FirstOrderDriver does.
  if(do_thermal_emission) {
    const int nlay = twostream_interface_->nlayers();
    Range rlev(0, nlay);
    Array<double, 1> bb_input(twostream_interface_->thermal_bb_input());
    const Array<double, 1> bb_save(bb_input(rlev).copy());
    const double surfbb_save = twostream_interface_->surfbb();
    const bool prof_save = twostream_interface_->do_profile_wfs();
    const bool surf_save = twostream_interface_->do_surface_wfs();
    twostream_interface_->do_profile_wfs(false);
    twostream_interface_->do_surface_wfs(false);
    auto run = [&]() {
      calculate_rt();
      return twostream_interface_->intensity_toa()(0);
    };

    bb_input(rlev) = 0.0;
    twostream_interface_->surfbb(0.0);
    const double solar = do_solar_sources ? run() : 0.0;
    twostream_interface_->surfbb(1.0);
    jac_surf_temp.resize(1);
    jac_surf_temp(0) = run() - solar;
    twostream_interface_->surfbb(0.0);
    jac_atm_temp.resize(nlay + 1, 1);
    for(int lev = 0; lev <= nlay; ++lev) {
      bb_input(rlev) = 0.0;
      bb_input(lev) = 1.0;
      jac_atm_temp(lev, 0) = run() - solar;
    }

    bb_input(rlev) = bb_save;
    twostream_interface_->surfbb(surfbb_save);
    twostream_interface_->do_profile_wfs(prof_save);
    twostream_interface_->do_surface_wfs(surf_save);
    calculate_rt();
  }
}

void TwostreamRtDriver::notify_update(const RtAtmosphere& atm)
{
  if(twostream_interface_->nlayers() != atm.number_layer()) {
    twostream_interface_->nlayers(atm.number_layer());
    twostream_interface_->ntotal(2 * atm.number_layer());
  }
  SpurrBrdfType stype = atm.ground()->spurr_brdf_type();
  if(stype != surface_type()) {
    surface_type_ = stype;
    brdf_driver()->initialize_brdf_inputs(surface_type_);
  }
}
