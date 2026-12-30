#pragma once

#include <boost/shared_ptr.hpp>
#include <blitz/array.h>
#include <vector>
#include "array_ad.h"
#include "generic_object.h"
#include "rt_atmosphere.h"

#include "spurr_brdf_driver.h"

/****************************************************************/ /**
  Contains classes to abstract away details in various Spurr
  Radiative Transfer software.
*******************************************************************/

namespace FullPhysics {

/****************************************************************/ /**
  Abstracts away set up of Radiative Transfer software from Rob
  Spurr into a simpler common inteface used by the L2 software

  This interface should be independent of the L2 Atmosphere
  class to make unit testing easier.
*******************************************************************/

class SpurrRtDriver : public Printable<SpurrRtDriver> {

public:
  explicit SpurrRtDriver(bool do_solar = true, bool do_thermal = false)
    : do_solar_sources(do_solar), do_thermal_emission(do_thermal)
  {
  }

  //-----------------------------------------------------------------------
  /// Some drivers may have assumptions about the number of layers or
  /// surface type. They can override this function to handle any
  /// changes to the atm. Default is to do nothing.
  //-----------------------------------------------------------------------

  virtual void notify_update([[maybe_unused]] const RtAtmosphere& atm) {}

  //-----------------------------------------------------------------------
  /// Surface type the driver is set up for, or NOT_SET for a
  /// driver that isn't set up for one. SpurrRt compares it with the
  /// ground's, and calls notify_update when they differ.
  //-----------------------------------------------------------------------

  virtual SpurrBrdfType surface_type() const { return SpurrBrdfType::NOT_SET; }

  /// Computes reflectance without jacobians
  virtual const blitz::Array<double, 1> reflectance_calculate(
      const blitz::Array<double, 1>& height_grid, double sza, double azm,
      double zen, SpurrBrdfType surface_type,
      const blitz::Array<double, 1>& surface_parameters,
      const blitz::Array<double, 1>& od, const blitz::Array<double, 1>& ssa,
      const blitz::Array<double, 3>& pf, double surface_bb = 0,
      const blitz::Array<double, 1>& atmosphere_bb = blitz::Array<double, 1>());

  // Computes reflectance and jacobians for profiles as well as surface
  virtual void reflectance_and_jacobian_calculate(
      const blitz::Array<double, 1>& height_grid, double sza, double azm,
      double zen, SpurrBrdfType surface_type,
      ArrayAd<double, 1>& surface_parameters, const ArrayAd<double, 1>& od,
      const ArrayAd<double, 1>& ssa, const ArrayAd<double, 3>& pf,
      blitz::Array<double, 1>& reflectance, blitz::Array<double, 3>& jac_atm,
      blitz::Array<double, 2>& jac_surf_param,
      blitz::Array<double, 1>& jac_surf_temp,
      blitz::Array<double, 2>& jac_atm_temp, double surface_bb = 0,
      const blitz::Array<double, 1>& atmosphere_bb = blitz::Array<double, 1>());

  /// Computes reflectance without jacobians for several viewing
  /// geometries sharing one atmosphere. See setup_multi_view_geometry for
  /// the geometries; the result is number_geometry() x number of Stokes.
  virtual const blitz::Array<double, 2> reflectance_multi_view_calculate(
      const blitz::Array<double, 1>& height_grid,
      const blitz::Array<double, 1>& sza, const blitz::Array<double, 1>& azm,
      const blitz::Array<double, 1>& zen, SpurrBrdfType surface_type,
      const blitz::Array<double, 1>& surface_parameters,
      const blitz::Array<double, 1>& od, const blitz::Array<double, 1>& ssa,
      const blitz::Array<double, 3>& pf);

  /// Computes reflectance and jacobians for several viewing geometries
  /// sharing one atmosphere. Outputs have the geometry as the first
  /// dimension, otherwise as for reflectance_and_jacobian_calculate.
  virtual void reflectance_and_jacobian_multi_view_calculate(
      const blitz::Array<double, 1>& height_grid,
      const blitz::Array<double, 1>& sza, const blitz::Array<double, 1>& azm,
      const blitz::Array<double, 1>& zen, SpurrBrdfType surface_type,
      ArrayAd<double, 1>& surface_parameters, const ArrayAd<double, 1>& od,
      const ArrayAd<double, 1>& ssa, const ArrayAd<double, 3>& pf,
      blitz::Array<double, 2>& reflectance, blitz::Array<double, 4>& jac_atm,
      blitz::Array<double, 3>& jac_surf_param,
      blitz::Array<double, 2>& jac_surf_temp,
      blitz::Array<double, 3>& jac_atm_temp);

  /// Access to BRDF driver
  const boost::shared_ptr<SpurrBrdfDriver> brdf_driver() const
  {
    return brdf_driver_;
  }

  /// Setup height grid, should only be called once per instance or if
  /// the height grid changes
  virtual void
  setup_height_grid(const blitz::Array<double, 1>& height_grid) = 0;

  /// Setup viewing geometry, should only be called once per instance or if
  /// the viewing geometry changes
  virtual void setup_geometry(double sza, double azm, double zen) = 0;

  //-----------------------------------------------------------------------
  /// Setup several viewing geometries sharing one atmosphere: each solar
  /// zenith angle in sza with each (relative azimuth, viewing zenith) pair
  /// in azm and zen, so there are sza.rows() * zen.rows() geometries,
  /// ordered with the solar angle varying slowest. This also sets up the
  /// geometry of the BRDF driver. The default handles only one geometry;
  /// drivers that can compute several in one call override this. A later
  /// call to setup_geometry goes back to a single geometry.
  //-----------------------------------------------------------------------

  virtual void setup_multi_view_geometry(const blitz::Array<double, 1>& sza,
                                         const blitz::Array<double, 1>& azm,
                                         const blitz::Array<double, 1>& zen);

  /// Number of geometries computed by calculate_rt
  virtual int number_geometry() const { return 1; }

  /// Set up thermal emission inputs
  virtual void
  setup_thermal_inputs(double surface_bb,
                       const blitz::Array<double, 1>& atmosphere_bb) = 0;

  /// Set up optical depth, single scattering albedo and phase function
  /// Should be called per spectral point
  virtual void setup_optical_inputs(const blitz::Array<double, 1>& od,
                                    const blitz::Array<double, 1>& ssa,
                                    const blitz::Array<double, 3>& pf) = 0;

  /// Mark that we are not retrieving weighting functions
  virtual void clear_linear_inputs() = 0;

  /// Set up linearization, weighting functions
  virtual void setup_linear_inputs(const ArrayAd<double, 1>& od,
                                   const ArrayAd<double, 1>& ssa,
                                   const ArrayAd<double, 3>& pf,
                                   bool do_surface_linearization) = 0;

  /// Perform radiative transfer calculation with the values
  /// setup by setup_optical_inputs and setup_linear_inputs
  virtual void calculate_rt() const = 0;

  /// Number of scattering-matrix (de-Rooij) elements the driver needs from
  /// the phase function. Scalar codes (LIDORT, 2stream) use only the phase
  /// function moment (1); vector codes (VLIDORT with nstokes > 1) use the
  /// full set of 6.
  virtual int number_scattering_matrix_elements() const { return 1; }

  /// Retrieve the intensity value calculated
  virtual const blitz::Array<double, 1> get_intensity() const = 0;

  /// Copy jacobians out of internal xdata structures
  virtual void copy_jacobians(blitz::Array<double, 3>& jac_atm,
                              blitz::Array<double, 2>& jac_surf_params,
                              blitz::Array<double, 1>& jac_surf_temp,
                              blitz::Array<double, 2>& jac_atm_temp) const = 0;

  /// Retrieve the Stokes values of every geometry, number_geometry() x
  /// number of Stokes. The default handles a single geometry.
  virtual const blitz::Array<double, 2> get_multi_view_intensity() const;

  /// Copy jacobians of every geometry, with the geometry as the first
  /// dimension and the rest as in copy_jacobians. The default handles a
  /// single geometry.
  virtual void
  copy_multi_view_jacobians(blitz::Array<double, 4>& jac_atm,
                            blitz::Array<double, 3>& jac_surf_params,
                            blitz::Array<double, 2>& jac_surf_temp,
                            blitz::Array<double, 3>& jac_atm_temp) const;
  virtual void print(std::ostream& Os) const { Os << "SpurrRtDriver"; }

  //-----------------------------------------------------------------------
  /// The settings the driver's own functions change after construction
  /// (e.g. set_plane_parallel, set_downwelling). The RT classes keep them
  /// in an archive, and give them to the driver they make on a load.
  /// Empty for a driver that has none.
  //-----------------------------------------------------------------------

  virtual std::vector<int> settings() const { return {}; }
  virtual void settings(const std::vector<int>& V);

  //-----------------------------------------------------------------------
  /// True if a setting that is only in the Fortran types was changed after
  /// construction, which an archive without the full state loses.
  //-----------------------------------------------------------------------

  bool has_unsaved_settings() const
  {
    return fortran_settings() != constructed_settings;
  }

protected:
  /// Check the sizes and values given to setup_optical_inputs, for a
  /// driver set up for Number_layer layers that reads Minimum_moment rows
  /// of the phase function
  static void check_optical_inputs(const blitz::Array<double, 1>& od,
                                   const blitz::Array<double, 1>& ssa,
                                   const blitz::Array<double, 3>& pf,
                                   int Number_layer, int Minimum_moment);

  /// The drivers take the derivatives of the three with respect to the same
  /// variables
  static void check_linear_inputs(const ArrayAd<double, 1>& od,
                                  const ArrayAd<double, 1>& ssa,
                                  const ArrayAd<double, 3>& pf);

  /// The settings that are only in the Fortran types, which users of the
  /// interface objects change directly.
  virtual std::vector<double> fortran_settings() const { return {}; }

  /// For the end of a constructor, see has_unsaved_settings
  void keep_constructed_settings()
  {
    constructed_settings = fortran_settings();
  }

  bool do_solar_sources, do_thermal_emission;

  /// Spurr BRDF class interface class to use
  mutable boost::shared_ptr<SpurrBrdfDriver> brdf_driver_;
private:
  // Not in an archive: a driver read from one has settings nobody knows the
  // origin of, so has_unsaved_settings is true for it
  std::vector<double> constructed_settings;
  FP_SERIALIZABLE();
};

}

FP_EXPORT_KEY(SpurrRtDriver);
