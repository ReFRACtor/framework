%include "fp_common.i"
%{
#include "first_order_driver.h"
%}

%import "first_order_interface.i"

%base_import(spurr_rt_driver)

%fp_shared_ptr(FullPhysics::FirstOrderDriver);

namespace FullPhysics {

// Force to be not abstract
%feature("notabstract") FirstOrderDriver;
  
class FirstOrderDriver : public SpurrRtDriver {
public:
  FirstOrderDriver(int number_layers, SpurrBrdfType surface_type, int number_streams, int number_moments,
		   bool do_solar = true, bool do_thermal = false);
  %python_attribute(number_moment, int);
  %python_attribute(number_stream, int);
  %python_attribute(number_layers, int);
  %python_attribute(surface_type, SpurrBrdfType);
  %python_attribute(downwelling, bool);
  %python_attribute_with_set(do_deltam_scaling, bool);
  void set_downwelling(bool do_downwelling);

  virtual void set_plane_parallel();
  virtual void set_pseudo_spherical();
  virtual void set_line_of_sight();

  virtual void setup_height_grid(const blitz::Array<double, 1>& height_grid);
  virtual void setup_geometry(double sza, double azm, double zen);

  virtual void setup_thermal_inputs(double surface_bb, const blitz::Array<double, 1>& atmosphere_bb);

  virtual void setup_optical_inputs(const blitz::Array<double, 1>& od, 
                                    const blitz::Array<double, 1>& ssa,
                                    const blitz::Array<double, 3>& pf);

  virtual void clear_linear_inputs();
  virtual void setup_linear_inputs(const ArrayAd<double, 1>& od,
                                   const ArrayAd<double, 1>& ssa,
                                   const ArrayAd<double, 3>& pf,
                                   bool do_surface_linearization);

  virtual void calculate_rt() const;
  virtual const blitz::Array<double, 1> get_intensity() const;
  virtual void copy_jacobians(blitz::Array<double, 3>& jac_atm,
                              blitz::Array<double, 2>& jac_surf_param,
                              blitz::Array<double, 1>& jac_surf_temp,
                              blitz::Array<double, 2>& jac_atm_temp) const;

  %python_attribute(geometry_interface, boost::shared_ptr<Fo_Sswpgeometry_Master>);
  %python_attribute(solar_interface, boost::shared_ptr<Fo_Scalarss_Rtcalcs_Ilps>);

  %pickle_serialization();
};
}
