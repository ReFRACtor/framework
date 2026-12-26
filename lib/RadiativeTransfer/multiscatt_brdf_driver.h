#ifndef MULTISCATT_BRDF_DRIVER_H
#define MULTISCATT_BRDF_DRIVER_H

#include "spurr_brdf_driver.h"
#include "spurr_interface_masters.h"

namespace FullPhysics {

/****************************************************************//**
  Common behavior of LIDORT and VLIDORT BRDF drivers
 *******************************************************************/

class MultiScattBrdfDriver : public SpurrBrdfDriver {
public:

  virtual ~MultiScattBrdfDriver() = default;

  /// Interface to the underlying BRDF interface
  virtual const boost::shared_ptr<Spurr_Brdf_Lin_Sup_Masters_Base> brdf_interface() const = 0;

  void setup_geometry(double sza, double azm, double zen) override;
  virtual void setup_multi_view_geometry(const blitz::Array<double, 1>& sza,
                                         const blitz::Array<double, 1>& azm,
                                         const blitz::Array<double, 1>& zen);

  int n_brdf_kernels() const override;

  int n_kernel_factor_wfs() const override;
  int n_kernel_params_wfs() const override;
  int n_surface_wfs() const override;
  bool do_kparams_derivs(const int kernel_index) const override;
  bool do_shadow_effect() const override;

protected:
  MultiScattBrdfDriver(int nstream, int nmoment);
  MultiScattBrdfDriver() = default;

  int nstream_;
  int nmoment_;

  void init();

  void calculate_brdf() const override;

  void n_brdf_kernels(const int n_kernels) override;
  void n_kernel_factor_wfs(const int n_factors) override;
  void n_kernel_params_wfs(const int n_params) override;
  void n_surface_wfs(const int n_wfs) override;
  void do_kparams_derivs(const int kernel_index, const bool do_kparams) override;
  void do_shadow_effect(const bool do_shadow) const override;

  void initialize_kernel_parameters(const int kernel_index,
                                            const int which_brdf,
                                            const bool lambertian_flag,
                                            const int n_brdf_parameters,
                                            const bool do_factor_wfs,
                                            const blitz::Array<bool, 1>& do_params_wfs) override;

private:

  friend class boost::serialization::access;
  template<class Archive> void serialize(Archive & ar, const unsigned int version);
  template<class Archive> void save(Archive & ar, const unsigned int version) const;
  template<class Archive> void load(Archive & ar, const unsigned int version);
};

}

FP_EXPORT_KEY(MultiScattBrdfDriver);

#endif
