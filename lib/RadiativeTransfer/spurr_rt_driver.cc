#include "spurr_rt_driver.h"
#include "fp_serialize_support.h"
#include "ground.h"
#include "fp_exception.h"

using namespace FullPhysics;
using namespace blitz;

#ifdef FP_HAVE_BOOST_SERIALIZATION

template<class Archive>
void SpurrRtDriver::serialize(Archive & ar,
                              const unsigned int UNUSED(version))
{
  FP_GENERIC_BASE(SpurrRtDriver);
  ar & FP_NVP(do_solar_sources) & FP_NVP(do_thermal_emission)
    & FP_NVP_(brdf_driver);
}

FP_IMPLEMENT(SpurrRtDriver);

#endif

//-----------------------------------------------------------------------
/// Calculates intensity value with the given inputs
//-----------------------------------------------------------------------

const Array<double,1> SpurrRtDriver::reflectance_calculate(const Array<double, 1>& height_grid,
                                                           double sza, double azm, double zen,
                                                           int surface_type,
                                                           const Array<double, 1>& surface_parameters,
                                                           const Array<double, 1>& od, 
                                                           const Array<double, 1>& ssa,
                                                           const Array<double, 3>& pf,
                                                           double surface_bb,
                                                           const Array<double, 1>& atmosphere_bb)
{
  // Initialize scene 
  setup_height_grid(height_grid);
  brdf_driver_->setup_geometry(sza, azm, zen);
  setup_geometry(sza, azm, zen);

  // Set up BRDF inputs, here we throw away the jacobian
  // value of the surface parameters
  ArrayAd<double, 1> surf_param_ad(surface_parameters.rows(), 0);
  surf_param_ad.value() = surface_parameters;
  ArrayAd<double, 1> lidort_surf = brdf_driver_->setup_brdf_inputs(surface_type, surf_param_ad);

  // Set up LIDORT inputs and run
  setup_optical_inputs(od, ssa, pf);

  if (do_thermal_emission)
      setup_thermal_inputs(surface_bb, atmosphere_bb);

  clear_linear_inputs();
  calculate_rt();

  // Return answer
  return get_intensity();
}

//-----------------------------------------------------------------------
/// Calculates intensity, profile and surface weighting factors (jacobians)
/// with the given inputs
//-----------------------------------------------------------------------

void SpurrRtDriver::reflectance_and_jacobian_calculate(const Array<double, 1>& height_grid,
                                                       double sza, double azm, double zen,
                                                       int surface_type,
                                                       ArrayAd<double, 1>& surface_parameters,
                                                       const ArrayAd<double, 1>& od, 
                                                       const ArrayAd<double, 1>& ssa,
                                                       const ArrayAd<double, 3>& pf,
                                                       Array<double, 1>& reflectance,
                                                       Array<double, 3>& jac_atm, 
                                                       Array<double, 2>& jac_surf_param,
                                                       Array<double, 1>& jac_surf_temp,
                                                       Array<double, 2>& jac_atm_temp,
                                                       double surface_bb,
                                                       const Array<double, 1>& atmosphere_bb)

{
  // Initialize scene 
  setup_height_grid(height_grid);
  brdf_driver_->setup_geometry(sza, azm, zen);
  setup_geometry(sza, azm, zen);

  // Set up BRDF inputs and run
  surface_parameters = brdf_driver_->setup_brdf_inputs(surface_type, surface_parameters);

  setup_optical_inputs(od.value(), ssa.value(), pf.value());

  if (do_thermal_emission)
      setup_thermal_inputs(surface_bb, atmosphere_bb);

  bool do_surface_pd = true;
  setup_linear_inputs(od, ssa, pf, do_surface_pd);
  calculate_rt();

  // Copy values from LIDORT
  reflectance.reference(get_intensity());
  copy_jacobians(jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);
}

//-----------------------------------------------------------------------
/// Default for drivers that compute a single geometry per call.
//-----------------------------------------------------------------------

void SpurrRtDriver::setup_multi_view_geometry(const Array<double, 1>& sza,
                                              const Array<double, 1>& azm,
                                              const Array<double, 1>& zen)
{
  if(azm.rows() != zen.rows())
    throw Exception("azm and zen need to be the same size");
  if(sza.rows() != 1 || zen.rows() != 1)
    throw Exception("This RT driver only computes one geometry per call");
  brdf_driver_->setup_geometry(sza(0), azm(0), zen(0));
  setup_geometry(sza(0), azm(0), zen(0));
}

const Array<double, 2> SpurrRtDriver::get_multi_view_intensity() const
{
  Array<double, 1> stokes(get_intensity());
  Array<double, 2> res(1, stokes.rows());
  res(0, Range::all()) = stokes;
  return res;
}

void SpurrRtDriver::copy_multi_view_jacobians(Array<double, 4>& jac_atm, Array<double, 3>& jac_surf_param, Array<double, 2>& jac_surf_temp, Array<double, 3>& jac_atm_temp) const
{
  Array<double, 3> ja;
  Array<double, 2> jsp, jat;
  Array<double, 1> jst;
  copy_jacobians(ja, jsp, jst, jat);
  Range ra = Range::all();
  jac_atm.resize(1, ja.extent(firstDim), ja.extent(secondDim), ja.extent(thirdDim));
  jac_atm(0, ra, ra, ra) = ja;
  jac_surf_param.resize(1, jsp.extent(firstDim), jsp.extent(secondDim));
  jac_surf_param(0, ra, ra) = jsp;
  jac_surf_temp.resize(1, jst.extent(firstDim));
  if(jst.size() > 0)
    jac_surf_temp(0, ra) = jst;
  jac_atm_temp.resize(1, jat.extent(firstDim), jat.extent(secondDim));
  if(jat.size() > 0)
    jac_atm_temp(0, ra, ra) = jat;
}

//-----------------------------------------------------------------------
/// Calculates intensity values for several viewing geometries with the
/// given inputs. Thermal emission is not included.
//-----------------------------------------------------------------------

const Array<double, 2> SpurrRtDriver::reflectance_multi_view_calculate(const Array<double, 1>& height_grid,
                                                                       const Array<double, 1>& sza,
                                                                       const Array<double, 1>& azm,
                                                                       const Array<double, 1>& zen,
                                                                       int surface_type,
                                                                       const Array<double, 1>& surface_parameters,
                                                                       const Array<double, 1>& od,
                                                                       const Array<double, 1>& ssa,
                                                                       const Array<double, 3>& pf)
{
  setup_height_grid(height_grid);
  setup_multi_view_geometry(sza, azm, zen);

  ArrayAd<double, 1> surf_param_ad(surface_parameters.rows(), 0);
  surf_param_ad.value() = surface_parameters;
  ArrayAd<double, 1> rt_surf = brdf_driver_->setup_brdf_inputs(surface_type, surf_param_ad);

  setup_optical_inputs(od, ssa, pf);
  clear_linear_inputs();
  calculate_rt();
  return get_multi_view_intensity();
}

//-----------------------------------------------------------------------
/// Calculates intensity, profile and surface weighting factors
/// (jacobians) for several viewing geometries with the given inputs.
/// Thermal emission is not included.
//-----------------------------------------------------------------------

void SpurrRtDriver::reflectance_and_jacobian_multi_view_calculate(const Array<double, 1>& height_grid,
                                                                  const Array<double, 1>& sza,
                                                                  const Array<double, 1>& azm,
                                                                  const Array<double, 1>& zen,
                                                                  int surface_type,
                                                                  ArrayAd<double, 1>& surface_parameters,
                                                                  const ArrayAd<double, 1>& od,
                                                                  const ArrayAd<double, 1>& ssa,
                                                                  const ArrayAd<double, 3>& pf,
                                                                  Array<double, 2>& reflectance,
                                                                  Array<double, 4>& jac_atm,
                                                                  Array<double, 3>& jac_surf_param,
                                                                  Array<double, 2>& jac_surf_temp,
                                                                  Array<double, 3>& jac_atm_temp)
{
  setup_height_grid(height_grid);
  setup_multi_view_geometry(sza, azm, zen);

  surface_parameters = brdf_driver_->setup_brdf_inputs(surface_type, surface_parameters);

  setup_optical_inputs(od.value(), ssa.value(), pf.value());
  bool do_surface_pd = true;
  setup_linear_inputs(od, ssa, pf, do_surface_pd);
  calculate_rt();

  reflectance.reference(get_multi_view_intensity());
  copy_multi_view_jacobians(jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);
}
