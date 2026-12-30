#include "spurr_brdf_driver.h"
#include "spurr_brdf_types.h"
#include "fp_serialize_support.h"
#include <utility>

using namespace FullPhysics;
using namespace blitz;

// Shape parameters of the Li-sparse kernel in the MODIS BRDF/albedo
// product (Lucht, Schaaf and Strahler 2000): the crown height over the
// vertical radius h/b, and the vertical over the horizontal radius b/r.
static const double LISPARSE_HB = 2.0;
static const double LISPARSE_BR = 1.0;

template<class Archive>
void SpurrBrdfDriver::serialize(Archive& ar,
                                [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(SpurrBrdfDriver);
  // Note we don't actually want to save the brdf_factors and
  // brdf_params. These are references to arrays internal to the
  // various drivers (e.g., Twostream_Ls_Brdf_Supplement).
  // ar & FP_NVP(brdf_factors) & FP_NVP(brdf_params);

  // Dummy placeholder, just so we can have derived classes call
  // serialization of this. We use to have derived classes "know"
  // that the base class doesn't have anything. But seems better to
  // *always* have base classes do something, so we can add stuff in
  // the future w/o breaking a bunch of code.
  std::string p = "empty";
  ar& FP_NVP2("placeholder", p);
}

FP_IMPLEMENT(SpurrBrdfDriver);

//-----------------------------------------------------------------------
/// Initializes the BRDF kernels for the given Ground surface type
/// integer. A surface type might consist of multiple kernels.
//----------------------------------------------------------------------

void SpurrBrdfDriver::initialize_brdf_inputs(SpurrBrdfType surface_type)
{
  // initialize_brdf_kernel adds to these, so a change of surface type
  // starts over
  n_brdf_kernels(0);
  n_kernel_factor_wfs(0);
  n_kernel_params_wfs(0);
  n_surface_wfs(0);
  do_shadow_effect(false);

  switch(surface_type) {
  case SpurrBrdfType::LAMBERTIAN:
  case SpurrBrdfType::EMISSIVITY:
    initialize_brdf_kernel(SpurrBrdfType::LAMBERTIAN);
    break;
  case SpurrBrdfType::COXMUNK:
    initialize_brdf_kernel(SpurrBrdfType::COXMUNK);
    initialize_brdf_kernel(SpurrBrdfType::LAMBERTIAN);
    break;
  case SpurrBrdfType::BREONVEG:
  case SpurrBrdfType::BREONSOIL:
    initialize_brdf_kernel(SpurrBrdfType::RAHMAN);
    initialize_brdf_kernel(surface_type);
    break;
  case SpurrBrdfType::ROSSLI:
    // MODIS-type BRDF. The Spurr supplements require the Ross and Li
    // kernels together and with a Lambertian (or Cox-Munk) kernel.
    // Kernel order is fixed: 0 Lambertian, 1 Ross-thick, 2 Li-sparse.
    initialize_brdf_kernel(SpurrBrdfType::LAMBERTIAN);
    initialize_brdf_kernel(SpurrBrdfType::ROSSTHICK);
    initialize_brdf_kernel(SpurrBrdfType::LISPARSE);
    break;
  case SpurrBrdfType::ROSSLI_SCALED:
    // The same, with the scaled Ross-thick and Li-sparse kernels of the sRTLS model
    initialize_brdf_kernel(SpurrBrdfType::LAMBERTIAN);
    initialize_brdf_kernel(SpurrBrdfType::ROSSTHICK_SCALED);
    initialize_brdf_kernel(SpurrBrdfType::LISPARSE_SCALED);
    break;
  default:
    Exception e("Unhandled BRDF type index: ");
    e << std::to_underlying(surface_type);
    throw e;
  }
}

//-----------------------------------------------------------------------
/// Initializes a specific BRDF kernel based on the kernel type integer
/// Each call adds a new kernel setup to the BRDF interface, meaning
/// multiple calls are set up by successive calls to this method.
//----------------------------------------------------------------------

void SpurrBrdfDriver::initialize_brdf_kernel(SpurrBrdfType which_brdf)
{
  // Increment kernel index
  int kernel_index = n_brdf_kernels();
  n_brdf_kernels(n_brdf_kernels() + 1);

  bool lambertian_flag = false;
  int n_brdf_parameters;
  bool do_factor_wfs;
  Array<bool, 1> do_params_wfs;
  switch(which_brdf) {
  case SpurrBrdfType::LAMBERTIAN:
    lambertian_flag = true;
    n_brdf_parameters = 1;

    do_factor_wfs = true;

    do_params_wfs.resize(n_brdf_parameters);
    do_params_wfs(0) = false;
    break;
  case SpurrBrdfType::COXMUNK:
    n_brdf_parameters = 3;

    do_factor_wfs = false;

    do_params_wfs.resize(n_brdf_parameters);
    do_params_wfs(0) = true;
    do_params_wfs(1) = true;
    do_params_wfs(2) = false;
    break;
  case SpurrBrdfType::RAHMAN:
    n_brdf_parameters = 3;

    do_factor_wfs = true;

    do_params_wfs.resize(n_brdf_parameters);
    do_params_wfs = true;
    break;
  case SpurrBrdfType::BREONVEG:
  case SpurrBrdfType::BREONSOIL:
  case SpurrBrdfType::ROSSTHICK:
  case SpurrBrdfType::ROSSTHICK_SCALED:
    // No free parameters. The solver code still wants one slot
    // for the parameter array, so ask for one that is not used.
    n_brdf_parameters = 1;

    do_factor_wfs = true;

    do_params_wfs.resize(n_brdf_parameters);
    do_params_wfs(0) = false;
    break;
  case SpurrBrdfType::LISPARSE:
  case SpurrBrdfType::LISPARSE_SCALED:
    // Two shape parameters, h/b and b/r, held fixed (no derivatives). The scaled kernel
    // has them built in and does not read them.
    n_brdf_parameters = 2;

    do_factor_wfs = true;

    do_params_wfs.resize(n_brdf_parameters);
    do_params_wfs = false;
    break;
  default:
    Exception e("Unhandled BRDF kernel type: ");
    e << std::to_underlying(which_brdf);
    throw e;
  }

  initialize_kernel_parameters(kernel_index, which_brdf, lambertian_flag,
                               n_brdf_parameters, do_factor_wfs, do_params_wfs);

  // Count number of wfs and add to total(s)
  int n_factor_wfs = do_factor_wfs ? 1 : 0;
  int n_param_wfs =
      static_cast<int>(sum(where(do_params_wfs(Range::all()) == true, 1, 0)));

  n_kernel_factor_wfs(n_kernel_factor_wfs() + n_factor_wfs);
  n_kernel_params_wfs(n_kernel_params_wfs() + n_param_wfs);
  n_surface_wfs(n_surface_wfs() + n_factor_wfs + n_param_wfs);

  // Determine if any parameter wfs are computed for current kernel
  do_kparams_derivs(kernel_index, any(do_params_wfs(Range::all())));
}

//-----------------------------------------------------------------------
/// Sets up the BRDF inputs to be used by the BRDF calculation code
/// This routine is intended to be called for each spectral point
//-----------------------------------------------------------------------

ArrayAd<double, 1>
SpurrBrdfDriver::setup_brdf_inputs(SpurrBrdfType surface_type,
                                   const ArrayAd<double, 1>& surface_parameters)
{
  // Copy input surface parameters as the returned value may
  // be modified to properly account for changes to parameters
  // made for use inside of RT
  ArrayAd<double, 1> rt_surf_params(surface_parameters.copy());

  // Map kernel parameter indexes to indexes in surface_parameter input array
  // Due to heritiage code these two will not always match up, but we need
  // to know which indexes of the paremeters array to properly account for jacobians
  Array<int, 1> parameter_indexes;

  switch(surface_type) {
  case SpurrBrdfType::LAMBERTIAN:
  case SpurrBrdfType::EMISSIVITY:
    parameter_indexes.resize(1);
    parameter_indexes(0) = 0;

    if(surface_type == SpurrBrdfType::EMISSIVITY) {
      // LIDORT can compute emissivity for any BRDF, but if it is the explicitly
      // set up as a surface type then set up lambertian surface as 1.0 - emissivity value
      // Value must be modified in place to make jacobians work correctly
      rt_surf_params(0) = 1.0 - rt_surf_params(0);
    }

    setup_lambertian_inputs(0, rt_surf_params, parameter_indexes);

    break;
  case SpurrBrdfType::COXMUNK:
    parameter_indexes.resize(3);
    parameter_indexes(0) = 0;
    parameter_indexes(1) = 1;
    parameter_indexes(2) = 3;
    setup_coxmunk_inputs(0, rt_surf_params, parameter_indexes);

    // lamberitan component to coxmunk
    parameter_indexes.resize(1);
    parameter_indexes(0) = 2;
    setup_lambertian_inputs(1, rt_surf_params, parameter_indexes);
    break;
  case SpurrBrdfType::BREONVEG:
  case SpurrBrdfType::BREONSOIL:
    parameter_indexes.resize(4);
    parameter_indexes(0) = 0; // rahman kernel factor
    parameter_indexes(1) = 1; // hotspot parameter
    parameter_indexes(2) = 2; // asymmetry
    parameter_indexes(3) = 3; // anisotropy_parameter
    setup_rahman_inputs(0, rt_surf_params, parameter_indexes);

    parameter_indexes.resize(1);
    parameter_indexes(0) = 4; // breon kernel factor
    setup_breon_inputs(1, rt_surf_params, parameter_indexes);
    break;
  case SpurrBrdfType::ROSSLI_SCALED:
  case SpurrBrdfType::ROSSLI:
    // surface_parameters from GroundRossLi are, in order:
    //   0: Kiso, the weight of the Lambertian kernel (isotropic)
    //   1: Kvol, the weight of the Ross-thick kernel (volumetric)
    //   2: Kgeo, the weight of the Li-sparse kernel (geometric)
    parameter_indexes.resize(1);
    parameter_indexes(0) = 0;
    setup_lambertian_inputs(0, rt_surf_params, parameter_indexes);

    parameter_indexes(0) = 1;
    setup_rossthick_inputs(1, rt_surf_params, parameter_indexes);

    parameter_indexes(0) = 2;
    setup_lisparse_inputs(2, rt_surf_params, parameter_indexes);
    break;
  default:
    Exception e("Unhandled BRDF type index: ");
    e << std::to_underlying(surface_type);
    throw e;
  }

  // 2stream's supplement gets the derivative of the emissivity by a kernel's factor
  // by dividing by that factor, which is NaN for a factor of 0 (a Cox-Munk
  // surface without a Lambertian part, a surface of emissivity 1). A factor
  // too small to change any sum gives the right derivative.
  const double negligible_factor = 1e-200;
  for(int i = 0; i < n_brdf_kernels(); ++i)
    if(brdf_factors(i) == 0)
      brdf_factors(i) = negligible_factor;

  // Calculate BRDF base on all input setup
  calculate_brdf();

  return rt_surf_params;
}

void SpurrBrdfDriver::setup_lambertian_inputs(
    int kernel_index, ArrayAd<double, 1>& surface_parameters,
    const Array<int, 1>& parameter_indexes)
{
  // brdf_params value only used if do_brdf_surface = True
  // albedo set to brdf weighting function so that weighting function
  // calculated automatically. The brdf parameters for Lambertian
  // do not have a wf defined for them
  int albedo_idx = parameter_indexes(0);
  brdf_factors(kernel_index) = surface_parameters(albedo_idx).value();

  // According to LIDORT user's guide section "2.7.1 BRDFs as a sum of kernel functions" this should be 1.0
  brdf_params(kernel_index, 0) = 1.0;
}

void SpurrBrdfDriver::setup_coxmunk_inputs(
    int kernel_index, ArrayAd<double, 1>& surface_parameters,
    const Array<int, 1>& parameter_indexes)
{
  brdf_factors(kernel_index) = 1.0;

  // Modify surface_parameters in place so that jacobians reflect modifications
  int ws_idx = parameter_indexes(0);
  int refr_idx = parameter_indexes(1);
  int shadow_idx = parameter_indexes(2);

  // windspeed
  surface_parameters(ws_idx) = 0.003 + 0.00512 * surface_parameters(ws_idx);
  brdf_params(kernel_index, 0) = surface_parameters(ws_idx).value();
  // refactive index of water (squared)
  surface_parameters(refr_idx) =
      surface_parameters(refr_idx) *
      surface_parameters(refr_idx); // refractive index of air
  brdf_params(kernel_index, 1) = surface_parameters(refr_idx).value();
  // shadowing flag, for kernel routine
  // kernel routine seems to use this value despite shadowing flag below
  brdf_params(kernel_index, 2) = surface_parameters(shadow_idx).value();

  // Shadowing flag that seems independent of value passed to kernel function,
  // or possibly value above is overwritten by this flag
  do_shadow_effect(surface_parameters(shadow_idx).value() > 0.0);
}

void SpurrBrdfDriver::setup_rahman_inputs(
    int kernel_index, ArrayAd<double, 1>& surface_parameters,
    const Array<int, 1>& parameter_indexes)
{
  // Modify surface_parameters in place so that jacobians reflect modifications
  int kf_idx = parameter_indexes(0);
  int ampl_idx = parameter_indexes(1);
  int asym_idx = parameter_indexes(2);
  int geom_idx = parameter_indexes(3);

  brdf_factors(kernel_index) = surface_parameters(kf_idx).value();

  // Overall amplitude
  brdf_params(kernel_index, 0) = surface_parameters(ampl_idx).value();
  // Asymmetry parameter
  brdf_params(kernel_index, 1) = surface_parameters(asym_idx).value();
  // Geometric factor
  brdf_params(kernel_index, 2) = surface_parameters(geom_idx).value();
}

void SpurrBrdfDriver::setup_breon_inputs(int kernel_index,
                                         ArrayAd<double, 1>& surface_parameters,
                                         const Array<int, 1>& parameter_indexes)
{
  int kf_idx = parameter_indexes(0);

  brdf_factors(kernel_index) = surface_parameters(kf_idx).value();
  brdf_params(kernel_index, 0) =
      2.25; // Refractive index squared, same as hardcoded value inside lrad, should be same as value in ground_brdf.cc
}

void SpurrBrdfDriver::setup_rossthick_inputs(
    int kernel_index, ArrayAd<double, 1>& surface_parameters,
    const Array<int, 1>& parameter_indexes)
{
  // The kernel weight is the Kvol of the MODIS BRDF product. The kernel
  // has no free parameters, the value here is not used by it.
  int kvol_idx = parameter_indexes(0);

  brdf_factors(kernel_index) = surface_parameters(kvol_idx).value();
  brdf_params(kernel_index, 0) = 0.0;
}

void SpurrBrdfDriver::setup_lisparse_inputs(
    int kernel_index, ArrayAd<double, 1>& surface_parameters,
    const Array<int, 1>& parameter_indexes)
{
  // The kernel weight is the Kgeo of the MODIS BRDF product.
  int kgeo_idx = parameter_indexes(0);

  brdf_factors(kernel_index) = surface_parameters(kgeo_idx).value();
  // Shape parameters of the Li-sparse kernel, the values the MODIS
  // BRDF/albedo product fixes: h/b = 2 (crown height over the vertical
  // radius) and b/r = 1 (vertical over horizontal radius).
  brdf_params(kernel_index, 0) = LISPARSE_HB;
  brdf_params(kernel_index, 1) = LISPARSE_BR;
}
