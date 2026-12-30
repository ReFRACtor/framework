#pragma once

#include "spurr_rt_driver.h"
#include "first_order_interface.h"

// Include BRDF driver interface from LIDORT driver
#include "lidort_brdf_driver.h"

/****************************************************************/ /**
  Driver for optimized first order of scattering RT
 *******************************************************************/

namespace FullPhysics {

class FirstOrderDriver : public SpurrRtDriver {
public:
  FirstOrderDriver(int number_layers, SpurrBrdfType surface_type,
                   int number_streams, int number_moments, bool do_solar = true,
                   bool do_thermal = false);

  void notify_update(const RtAtmosphere& atm) override;

  int number_moment() const { return num_moments_; }
  int number_stream() const { return num_streams_; }
  int number_layers() const { return num_layers_; }
  SpurrBrdfType surface_type() const override { return surface_type_; }

  void set_plane_parallel();
  void set_pseudo_spherical();
  void set_line_of_sight();

  void setup_height_grid(const blitz::Array<double, 1>& height_grid) override;
  void setup_geometry(double sza, double azm, double zen) override;

  void
  setup_thermal_inputs(double surface_bb,
                       const blitz::Array<double, 1>& atmosphere_bb) override;

  void setup_optical_inputs(const blitz::Array<double, 1>& od,
                            const blitz::Array<double, 1>& ssa,
                            const blitz::Array<double, 3>& pf) override;

  void clear_linear_inputs() override;
  void setup_linear_inputs(const ArrayAd<double, 1>& od,
                           const ArrayAd<double, 1>& ssa,
                           const ArrayAd<double, 3>& pf,
                           bool do_surface_linearization) override;

  void calculate_rt() const override;
  const blitz::Array<double, 1> get_intensity() const override;
  void copy_jacobians(blitz::Array<double, 3>& jac_atm,
                      blitz::Array<double, 2>& jac_surf_param,
                      blitz::Array<double, 1>& jac_surf_temp,
                      blitz::Array<double, 2>& jac_atm_temp) const override;

  const boost::shared_ptr<Fo_Sswpgeometry_Master> geometry_interface() const
  {
    return geometry;
  }
  const boost::shared_ptr<Fo_Scalarss_Rtcalcs_Ilps> solar_interface() const
  {
    return solar_interface_;
  }
  const boost::shared_ptr<Fo_Dtwpgeometry_Master>
  thermal_geometry_interface() const
  {
    return dt_geometry;
  }
  const boost::shared_ptr<Fo_Thermal_Rtcalcs_Ilps> thermal_interface() const
  {
    return thermal_interface_;
  }

  bool do_deltam_scaling() const { return do_deltam_scaling_; }
  void do_deltam_scaling(bool do_scaling) { do_deltam_scaling_ = do_scaling; }

  /// When true, output is the downwelling direct-thermal radiance at the
  /// bottom of the atmosphere instead of the upwelling radiance at the top.
  /// Only supported for thermal-only (no solar sources) drivers.
  bool downwelling() const
  {
    return do_thermal_emission && thermal_interface_->do_dnwelling();
  }
  void set_downwelling(bool do_downwelling);

  std::vector<int> settings() const override;
  void settings(const std::vector<int>& V) override;

private:
  void init_interfaces(int nlayers, SpurrBrdfType surface_type);
  void copy_geometry_flags();
  void setup_thermal_geometry();

  const blitz::Array<double, 1>
  deltam_trunc_factor(const blitz::Array<double, 3>& pf) const;
  const blitz::Array<double, 2>
  deltam_linear_trunc_factor(const ArrayAd<double, 3>& pf) const;

  int num_layers_ = 0;
  int num_moments_ = 0;
  int num_streams_ = 0;
  SpurrBrdfType surface_type_ = SpurrBrdfType::NOT_SET;
  // On by default, as in LIDORT. Archives before version 1 don't have it.
  bool do_deltam_scaling_ = true;

  blitz::Array<double, 1> height_diffs;

  boost::shared_ptr<Fo_Sswpgeometry_Master> geometry;
  boost::shared_ptr<Fo_Scalarss_Spherfuncs> legendre;
  boost::shared_ptr<Fo_Scalarss_Rtcalcs_Ilps> solar_interface_;

  // Direct-thermal-emission geometry and RT (only allocated when thermal
  // emission is enabled).
  boost::shared_ptr<Fo_Dtwpgeometry_Master> dt_geometry;
  boost::shared_ptr<Fo_Thermal_Rtcalcs_Ilps> thermal_interface_;

  // Specific implementation cast version of brdf_driver()
  boost::shared_ptr<LidortBrdfDriver> l_brdf_driver;
  FirstOrderDriver() = default;
  FP_SERIALIZABLE();
};

}

FP_EXPORT_KEY(FirstOrderDriver);
FP_CLASS_VERSION(FirstOrderDriver, 1);
