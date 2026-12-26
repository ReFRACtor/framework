#ifndef TWOSTREAM_DRIVER_H
#define TWOSTREAM_DRIVER_H

#include "spurr_rt_driver.h"
#include "twostream_interface.h"

namespace FullPhysics {

/****************************************************************/ /**
  TwoStream specific BRDF driver implementation
 *******************************************************************/

class TwostreamBrdfDriver : public SpurrBrdfDriver {
public:
  explicit TwostreamBrdfDriver(int surface_type);
  ~TwostreamBrdfDriver() override = default;

  void setup_geometry(double sza, double azm, double zen) override;

  /// Set up the surface for several geometries, each solar zenith angle
  /// in sza with each (azm, zen) pair, in observation geometry mode.
  virtual void setup_multi_view_geometry(const blitz::Array<double, 1>& sza,
                                         const blitz::Array<double, 1>& azm,
                                         const blitz::Array<double, 1>& zen);

  int n_brdf_kernels() const override;

  int n_kernel_factor_wfs() const override;
  int n_kernel_params_wfs() const override;
  int n_surface_wfs() const override;
  bool do_kparams_derivs(const int kernel_index) const override;
  bool do_shadow_effect() const override;

  boost::shared_ptr<Twostream_Ls_Brdf_Supplement> brdf_interface() const
  {
    return twostream_brdf_;
  }

protected:
  void calculate_brdf() const override;

  void n_brdf_kernels(const int n_kernels) override;
  void n_kernel_factor_wfs(const int n_factors) override;
  void n_kernel_params_wfs(const int n_params) override;
  void n_surface_wfs(const int n_wfs) override;
  void do_kparams_derivs(const int kernel_index,
                         const bool do_kparams) override;
  void do_shadow_effect(const bool do_shadow) const override;

  void initialize_kernel_parameters(
      const int kernel_index, const int which_brdf, const bool lambertian_flag,
      const int n_brdf_parameters, const bool do_factor_wfs,
      const blitz::Array<bool, 1>& do_params_wfs) override;

  boost::shared_ptr<Twostream_Ls_Brdf_Supplement> twostream_brdf_;
  TwostreamBrdfDriver() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
  template<class Archive>
  void save(Archive& ar, const unsigned int version) const;
  template<class Archive> void load(Archive& ar, const unsigned int version);
};

/****************************************************************/ /**
  TwoStream specific Radiative transfer driver implementation
 *******************************************************************/

class TwostreamRtDriver : public SpurrRtDriver {
public:
  TwostreamRtDriver(int nlayers, int surface_type,
                    bool do_fullquadrature = true, bool do_solar = true,
                    bool do_thermal = false);

  void notify_update(const RtAtmosphere& atm) override;
  void setup_height_grid(const blitz::Array<double, 1>& height_grid) override;
  void setup_geometry(double sza, double azm, double zen) override;

  // Several geometries in one call, using the observation geometry mode of
  // 2stream: each solar zenith angle in sza with each (azm, zen) pair is a
  // triplet, ordered with the solar angle varying slowest.
  void setup_multi_view_geometry(const blitz::Array<double, 1>& sza,
                                 const blitz::Array<double, 1>& azm,
                                 const blitz::Array<double, 1>& zen) override;
  int number_geometry() const override;
  const blitz::Array<double, 2> get_multi_view_intensity() const override;
  void copy_multi_view_jacobians(
      blitz::Array<double, 4>& jac_atm, blitz::Array<double, 3>& jac_surf_param,
      blitz::Array<double, 2>& jac_surf_temp,
      blitz::Array<double, 3>& jac_atm_temp) const override;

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

  boost::shared_ptr<TwostreamBrdfDriver> twostream_brdf_driver() const
  {
    return boost::shared_ptr<TwostreamBrdfDriver>(
        boost::dynamic_pointer_cast<TwostreamBrdfDriver>(brdf_driver_));
  }

  boost::shared_ptr<Twostream_Ls_Brdf_Supplement> brdf_interface() const
  {
    return twostream_brdf_driver()->brdf_interface();
  }

  boost::shared_ptr<Twostream_Lps_Master> twostream_interface() const
  {
    return twostream_interface_;
  }

  bool do_full_quadrature() const { return do_fullquadrature_; };
  int surface_type() const { return surface_type_; }
protected:
  void initialize_rt();

  int surface_type_ = 0;
  bool do_fullquadrature_ = false;

  boost::shared_ptr<Twostream_Lps_Master> twostream_interface_;
  TwostreamRtDriver() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
  template<class Archive>
  void save(Archive& ar, const unsigned int version) const;
  template<class Archive> void load(Archive& ar, const unsigned int version);
};

}

FP_EXPORT_KEY(TwostreamBrdfDriver);
FP_EXPORT_KEY(TwostreamRtDriver);
#endif
