#ifndef LIDORT_RT_DRIVER_H
#define LIDORT_RT_DRIVER_H

#include "multiscatt_rt_driver.h"
#include "lidort_brdf_driver.h"
#include "lidort_interface_masters.h"

namespace FullPhysics {

/****************************************************************/ /**
  LIDORT specific Radiative transfer interface implementation
 *******************************************************************/

class LidortRtDriver : public MultiScattRtDriver {
public:
  LidortRtDriver(int nstream, int nmoment, bool do_multi_scatt_only,
                 int surface_type, const blitz::Array<double, 1>& zen,
                 bool pure_nadir, bool do_solar_sources = true,
                 bool do_thermal_emission = false,
                 bool do_thermal_scattering = true);

  // Implements LIDORT specific extensions to MultiScattRtDriver actions
  void set_plane_parallel() override;
  void set_pseudo_spherical() override;
  void set_plane_parallel_plus_ss_correction() override;
  void set_line_of_sight() override;

  /// Abstract versions of interfaces
  const boost::shared_ptr<Spurr_Lps_Masters_Base> rt_interface() const override
  {
    return boost::dynamic_pointer_cast<Spurr_Lps_Masters_Base>(
        lidort_interface_);
  }

  const boost::shared_ptr<Spurr_Brdf_Lin_Sup_Masters_Base>
  brdf_interface() const override
  {
    return boost::dynamic_pointer_cast<LidortBrdfDriver>(brdf_driver_)
        ->brdf_interface();
  }

  /// LIDORT specific interfaces
  const boost::shared_ptr<LidortBrdfDriver> lidort_brdf_driver() const
  {
    return boost::shared_ptr<LidortBrdfDriver>(
        boost::dynamic_pointer_cast<LidortBrdfDriver>(brdf_driver_));
  }

  const boost::shared_ptr<Brdf_Lin_Sup_Masters> lidort_brdf_interface() const
  {
    return boost::dynamic_pointer_cast<LidortBrdfDriver>(brdf_driver_)
        ->lidort_brdf_interface();
  }

  const boost::shared_ptr<Lidort_Lps_Masters> lidort_interface() const
  {
    return lidort_interface_;
  }

  const blitz::Array<double, 1> get_intensity() const override;
  void copy_jacobians(blitz::Array<double, 3>& jac_atm,
                      blitz::Array<double, 2>& jac_surf_param,
                      blitz::Array<double, 1>& jac_surf_temp,
                      blitz::Array<double, 2>& jac_atm_temp) const override;

  void setup_multi_view_geometry(const blitz::Array<double, 1>& sza,
                                 const blitz::Array<double, 1>& azm,
                                 const blitz::Array<double, 1>& zen) override;
  const blitz::Array<double, 2> get_multi_view_intensity() const override;
  void copy_multi_view_jacobians(
      blitz::Array<double, 4>& jac_atm, blitz::Array<double, 3>& jac_surf_param,
      blitz::Array<double, 2>& jac_surf_temp,
      blitz::Array<double, 3>& jac_atm_temp) const override;

protected:
  void initialize_rt(int nstream, int nmoment, bool do_solar_sources,
                     bool do_thermal_emission,
                     bool do_thermal_scattering) override;
  void copy_brdf_sup_outputs() const override;
  void setup_phase_function(const blitz::Array<double, 3>& pf) override;
  void setup_linear_phase_function(const ArrayAd<double, 3>& pf) override;

  boost::shared_ptr<Lidort_Lps_Masters> lidort_interface_;

private:
  LidortRtDriver() = default;
  void initialize_interface(int nstream, int nmoment) override;

  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
  template<class Archive>
  void save(Archive& ar, const unsigned int version) const;
  template<class Archive> void load(Archive& ar, const unsigned int version);
};

}

FP_EXPORT_KEY(LidortRtDriver);

#endif
