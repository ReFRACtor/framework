#ifndef VLIDORT_RT_DRIVER_H
#define VLIDORT_RT_DRIVER_H

#include "multiscatt_rt_driver.h"
#include "vlidort_brdf_driver.h"
#include "vlidort_interface_masters.h"

namespace FullPhysics {

/****************************************************************/ /**
  LIDORT specific Radiative transfer interface implementation
 *******************************************************************/

class VLidortRtDriver : public MultiScattRtDriver {
public:
  VLidortRtDriver(int nstream, int nmoment, bool do_multi_scatt_only,
                  int surface_type, const blitz::Array<double, 1>& zen,
                  bool pure_nadir, int nstokes = 3,
                  bool do_solar_sources = true,
                  bool do_thermal_emission = false,
                  bool do_thermal_scattering = true);

  /// Number of Stokes parameters computed by this driver (1, 3 or 4)
  int number_stokes() const { return nstokes_; }

  /// Vector RT needs the full 6-element de-Rooij scattering matrix when
  /// nstokes > 1; scalar (nstokes == 1) needs only the phase function moment.
  int number_scattering_matrix_elements() const override
  {
    return nstokes_ > 1 ? 6 : 1;
  }

  /// Abstract versions of interfaces
  const boost::shared_ptr<Spurr_Lps_Masters_Base> rt_interface() const override
  {
    return boost::dynamic_pointer_cast<Spurr_Lps_Masters_Base>(
        vlidort_interface_);
  }

  const boost::shared_ptr<Spurr_Brdf_Lin_Sup_Masters_Base>
  brdf_interface() const override
  {
    return boost::dynamic_pointer_cast<VLidortBrdfDriver>(brdf_driver_)
        ->brdf_interface();
  }

  /// VLIDORT specific interfaces
  const boost::shared_ptr<VLidortBrdfDriver> vlidort_brdf_driver() const
  {
    return boost::shared_ptr<VLidortBrdfDriver>(
        boost::dynamic_pointer_cast<VLidortBrdfDriver>(brdf_driver_));
  }

  const boost::shared_ptr<VBrdf_Linsup_Masters> vlidort_brdf_interface() const
  {
    return boost::dynamic_pointer_cast<VLidortBrdfDriver>(brdf_driver_)
        ->vlidort_brdf_interface();
  }

  const boost::shared_ptr<VLidort_Lps_Masters> vlidort_interface() const
  {
    return vlidort_interface_;
  }

  const blitz::Array<double, 1> get_intensity() const override;
  void clear_linear_inputs() override;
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

  boost::shared_ptr<VLidort_Lps_Masters> vlidort_interface_;

  /// Number of Stokes parameters (1, 3 or 4)
  int nstokes_;

private:
  VLidortRtDriver() : nstokes_(3) {}
  void initialize_interface(int nstream, int nmoment) override;

  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
  template<class Archive>
  void save(Archive& ar, const unsigned int version) const;
  template<class Archive> void load(Archive& ar, const unsigned int version);
};

}

FP_EXPORT_KEY(VLidortRtDriver);

#endif
