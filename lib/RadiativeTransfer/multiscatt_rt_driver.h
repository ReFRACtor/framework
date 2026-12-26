#ifndef MULTISCATT_RT_DRIVER_H
#define MULTISCATT_RT_DRIVER_H

#include "spurr_rt_driver.h"
#include "spurr_interface_types.h"
#include "spurr_interface_masters.h"

/****************************************************************/ /**
  Contains classes to abstract away details of the common behaviors
  for setting up LIDORT and VLIDORT multiple scattering code
*******************************************************************/

namespace FullPhysics {

/****************************************************************/ /**
  Abstracts away set up of LIDORT and VLIDOR Radiative Transfer 
  software from Rob Spurr into a simpler common inteface to 
  reduce duplication of the setup to both multiple scattering codes.
*******************************************************************/

class MultiScattRtDriver : public SpurrRtDriver {

public:
  explicit MultiScattRtDriver(bool do_solar = true, bool do_thermal = false)
    : SpurrRtDriver(do_solar, do_thermal)
  {
  }

  virtual int number_moment() const;
  virtual int number_stream() const;
  virtual int surface_type() const { return surface_type_; }
  virtual bool do_multi_scatt_only() const { return do_multi_scatt_only_; }
  virtual bool do_thermal_scattering() const;
  virtual bool pure_nadir() const { return pure_nadir_; }

  /// When true, output is the downwelling radiance at the bottom of the
  /// atmosphere (an up-looking observer at the surface) rather than the
  /// upwelling radiance at the top of the atmosphere.
  bool downwelling() const;
  void set_downwelling(bool do_downwelling);

  void notify_update(const RtAtmosphere& atm) override;

  void setup_sphericity(blitz::Array<double, 1> zen, bool do_multi_scatt_only,
                        bool pure_nadir);
  virtual void set_plane_parallel();
  virtual void set_pseudo_spherical();
  virtual void set_plane_parallel_plus_ss_correction();
  virtual void set_line_of_sight();

  void setup_height_grid(const blitz::Array<double, 1>& height_grid) override;
  void setup_geometry(double sza, double azm, double zen) override;
  int number_geometry() const override;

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

  virtual const boost::shared_ptr<Spurr_Lps_Masters_Base>
  rt_interface() const = 0;
  virtual const boost::shared_ptr<Spurr_Brdf_Lin_Sup_Masters_Base>
  brdf_interface() const = 0;

protected:
  virtual void initialize_interface(int nstream, int nmoment) = 0;

  virtual void initialize_brdf(int surface_type);
  virtual void initialize_rt(int nstream, int nmoment, bool do_solar_sources,
                             bool do_thermal_emission,
                             bool do_thermal_scattering);

  void setup_doublet_geometry(const blitz::Array<double, 1>& sza,
                              const blitz::Array<double, 1>& azm,
                              const blitz::Array<double, 1>& zen);

  virtual void copy_brdf_sup_outputs() const = 0;
  virtual void setup_phase_function(const blitz::Array<double, 3>& pf) = 0;
  virtual void setup_linear_phase_function(const ArrayAd<double, 3>& pf) = 0;

  /// 0-based index of the output direction (up or down) in RT outputs
  int output_direction_index() const
  {
    return (downwelling() ? rt_pars_->dnidx() : rt_pars_->upidx()) - 1;
  }

  boost::shared_ptr<Spurr_Pars_Base> rt_pars_;

private:
  int surface_type_ = 0;
  bool do_multi_scatt_only_ = false;
  bool pure_nadir_ = false;

  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
  template<class Archive>
  void save(Archive& ar, const unsigned int version) const;
  template<class Archive> void load(Archive& ar, const unsigned int version);
};

}

FP_EXPORT_KEY(MultiScattRtDriver);

#endif
