#pragma once

#include "rt_atmosphere.h"

#include "constant.h"
#include "absorber.h"
#include "pressure.h"
#include "temperature.h"
#include "aerosol.h"
#include "ground.h"
#include "surface_temperature.h"
#include "relative_humidity.h"
#include "rayleigh.h"
#include "rayleigh_greek_moment.h"
#include "array_ad_cache.h"
#include "altitude.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class maintains the atmosphere portion of the state, and uses
  this to set up the atmosphere and ground information needed to run
  the Radiative transfer code.

  This particular implementation forwards most of the work to other
  classes such as Absorber and Aerosol. This class then coordinates
  these other classes, and provides the calculations needed to set up
  the RT code.

  For some set ups, aerosol_ptr and/or ground_ptr may be null. For a
  Rayleigh only atmosphere, we don't have any aerosol to include. For
  up looking (e.g., TCCON FTS), there is no ground portion included in
  the radiative transfer.

  To speed up the calculation of the Jacobian in LIDORT, we make use
  of "intermediate" variables instead of directly using state vector
  variables. A description of this in more detail can be found in 
  doc/LIDORT_Jacobian.pdf
*******************************************************************/
class AtmosphereLegacy : public RtAtmosphere,
                         public Observer<Aerosol>,
                         public Observer<Pressure> {
public:
  // Supply all atmospheric consituent classes
  AtmosphereLegacy(const boost::shared_ptr<Absorber>& absorberv,
                   const boost::shared_ptr<Pressure>& pressurev,
                   const boost::shared_ptr<Temperature>& temperaturev,
                   const boost::shared_ptr<Rayleigh>& rayleighv,
                   const boost::shared_ptr<Aerosol>& aerosolv,
                   const boost::shared_ptr<RelativeHumidity>& rhv,
                   const boost::shared_ptr<Ground>& groundv,
                   const boost::shared_ptr<SurfaceTemperature>& surface_tempv,
                   const std::vector<boost::shared_ptr<Altitude>>& altv,
                   const boost::shared_ptr<Constant>& C);

  // No surface temperature
  AtmosphereLegacy(const boost::shared_ptr<Absorber>& absorberv,
                   const boost::shared_ptr<Pressure>& pressurev,
                   const boost::shared_ptr<Temperature>& temperaturev,
                   const boost::shared_ptr<Rayleigh>& rayleighv,
                   const boost::shared_ptr<Aerosol>& aerosolv,
                   const boost::shared_ptr<RelativeHumidity>& rhv,
                   const boost::shared_ptr<Ground>& groundv,
                   const std::vector<boost::shared_ptr<Altitude>>& altv,
                   const boost::shared_ptr<Constant>& C);

  // No ground, no surface temperature
  AtmosphereLegacy(const boost::shared_ptr<Absorber>& absorberv,
                   const boost::shared_ptr<Pressure>& pressurev,
                   const boost::shared_ptr<Temperature>& temperaturev,
                   const boost::shared_ptr<Rayleigh>& rayleighv,
                   const boost::shared_ptr<Aerosol>& aerosolv,
                   const boost::shared_ptr<RelativeHumidity>& rhv,
                   const std::vector<boost::shared_ptr<Altitude>>& altv,
                   const boost::shared_ptr<Constant>& C);

  // No aerosol
  AtmosphereLegacy(const boost::shared_ptr<Absorber>& absorberv,
                   const boost::shared_ptr<Pressure>& pressurev,
                   const boost::shared_ptr<Temperature>& temperaturev,
                   const boost::shared_ptr<Rayleigh>& rayleighv,
                   const boost::shared_ptr<RelativeHumidity>& rhv,
                   const boost::shared_ptr<Ground>& groundv,
                   const boost::shared_ptr<SurfaceTemperature>& surface_tempv,
                   const std::vector<boost::shared_ptr<Altitude>>& altv,
                   const boost::shared_ptr<Constant>& C);

  // No aerosol, no surface temperature
  AtmosphereLegacy(const boost::shared_ptr<Absorber>& absorberv,
                   const boost::shared_ptr<Pressure>& pressurev,
                   const boost::shared_ptr<Temperature>& temperaturev,
                   const boost::shared_ptr<Rayleigh>& rayleighv,
                   const boost::shared_ptr<RelativeHumidity>& rhv,
                   const boost::shared_ptr<Ground>& groundv,
                   const std::vector<boost::shared_ptr<Altitude>>& altv,
                   const boost::shared_ptr<Constant>& C);

  // No ground, aerosol or surface temperature
  AtmosphereLegacy(const boost::shared_ptr<Absorber>& absorberv,
                   const boost::shared_ptr<Pressure>& pressurev,
                   const boost::shared_ptr<Temperature>& temperaturev,
                   const boost::shared_ptr<Rayleigh>& rayleighv,
                   const boost::shared_ptr<RelativeHumidity>& Rh,
                   const std::vector<boost::shared_ptr<Altitude>>& altv,
                   const boost::shared_ptr<Constant>& C);

  ArrayAdWithUnit<double, 1> altitude(int spec_index) const override;
  int number_spectrometer() const override
  {
    return static_cast<int>(alt.size());
  }
  int number_layer() const override
  {
    if(nlay < 0)
      nlay = pressure->number_layer();
    return nlay;
  }
  virtual AutoDerivative<double>
  column_optical_depth(double wn, int spec_index,
                       const std::string& Gas_name) const
  {
    int gas_index = absorber->gas_index(Gas_name);
    if(gas_index < 0) {
      Exception e;
      e << "Gas named " << Gas_name << " is not in the absorber";
      throw e;
    }
    if(totaltaug_cache) {
      // The cache holds one sensor's values: fill_cache empties it for
      // another sensor.
      if(spec_index != spec_index_tau_cache ||
         not totaltaug_cache->is_valid(wn))
        fill_cache(wn, spec_index);

      return (*totaltaug_cache)[wn](gas_index);
    } else {
      fill_cache(wn, spec_index);
      return totaltaug(gas_index);
    }
  }
  virtual boost::shared_ptr<ArrayAdCache<double, double, 1>>&
  column_optical_depth_cache()
  {
    return totaltaug_cache;
  };
  virtual ArrayAd<double, 1> optical_depth_wrt_rt(double wn,
                                                  int spec_index) const
  {
    fill_cache(wn, spec_index);
    return tau;
  }
  virtual ArrayAd<double, 1>
  single_scattering_albedo_wrt_rt(double wn, int spec_index) const
  {
    fill_cache(wn, spec_index);
    return omega;
  }
  virtual ArrayAd<double, 3>
  phase_function_moments_wrt_rt(double wn, int spec_index, int nummom = -1,
                                int numscat = -1) const
  {
    fill_cache(wn, spec_index);
    return scattering_moment_common(wn, nummom, numscat);
  }
  virtual ArrayAd<double, 1>
  optical_depth_wrt_state_vector(double wn, int spec_index) const;
  virtual ArrayAd<double, 1>
  single_scattering_albedo_wrt_state_vector(double wn, int spec_index) const;
  virtual ArrayAd<double, 3> phase_function_moments_wrt_state_vector(
      double wn, int spec_index, int nummom = -1, int numscat = -1) const;
  virtual ArrayAd<double, 1>
  optical_depth_wrt_rt(double wn, [[maybe_unused]] int spec_index,
                       const ArrayAd<double, 2>& iv) const
  {
    FunctionTimer ft(timer.function_timer());
    calc_rt_parameters(wn, iv);
    return tau;
  }
  virtual ArrayAd<double, 1>
  single_scattering_albedo_wrt_rt(double wn, [[maybe_unused]] int spec_index,
                                  const ArrayAd<double, 2>& iv) const
  {
    FunctionTimer ft(timer.function_timer());
    calc_rt_parameters(wn, iv);
    return omega;
  }
  virtual ArrayAd<double, 3>
  phase_function_moments_wrt_rt(double wn, [[maybe_unused]] int spec_index,
                                const ArrayAd<double, 2>& iv, int nummom = -1,
                                int numscat = -1) const
  {
    FunctionTimer ft(timer.function_timer());
    calc_rt_parameters(wn, iv);
    return scattering_moment_common(wn, nummom, numscat);
  }

  ArrayAd<double, 1> atmosphere_blackbody(double wn,
                                          int spec_index) const override;

  AutoDerivative<double> surface_blackbody(double wn,
                                           int spec_index) const override;

  virtual ArrayAd<double, 2> intermediate_variable(double wn,
                                                   int spec_index) const
  {
    fill_cache(wn, spec_index);
    return intermediate_v;
  }

  /// Included to satisfy RtAtmosphere interface, note that using this method will result
  /// in computing optical properties on every call, this function is not optimized since
  /// it is not intended of use, use AtmosphereStandard instead if you need access
  /// to OpticalProperties
  boost::shared_ptr<OpticalProperties>
  optical_properties(double wn, int spec_index) const override;

  const boost::shared_ptr<Ground> ground() const override { return ground_ptr; }

  // Use the state vector observer routines to update the length of the
  // state vector size used internally to allocated intermediate variables
  void notify_add(StateVector& Sv) override { sv_jac_size = Sv.state().rows(); }
  void notify_remove(StateVector& Sv) override
  {
    sv_jac_size = Sv.state().rows();
  }
  void notify_update(const StateVector& Sv) override
  {
    notify_update_do(*this);
    sv_jac_size = Sv.state().rows();
  }

  void print(std::ostream& Os) const override;
  void notify_update(const Aerosol& A) override;
  void notify_update([[maybe_unused]] const Pressure& P) override { nlay = -1; }

  std::string timer_info() const override;

  const boost::shared_ptr<Pressure>& pressure_ptr() const { return pressure; }
  const boost::shared_ptr<Absorber>& absorber_ptr() const { return absorber; }
  const boost::shared_ptr<Temperature>& temperature_ptr() const
  {
    return temperature;
  }
  const boost::shared_ptr<Aerosol>& aerosol_ptr() const { return aerosol; }
  const boost::shared_ptr<RelativeHumidity>& relative_humidity_ptr() const
  {
    return rh;
  }
  const boost::shared_ptr<Constant>& constant_ptr() const { return constant; }
  const boost::shared_ptr<Rayleigh>& rayleigh_ptr() const { return rayleigh; }
  const std::vector<boost::shared_ptr<Altitude>>& altitude_ptr() const
  {
    return alt;
  }
  const boost::shared_ptr<Altitude>& altitude_ptr(int Spec_index) const
  {
    range_check(Spec_index, 0, number_spectrometer());
    return alt[static_cast<std::size_t>(Spec_index)];
  }

  //-----------------------------------------------------------------------
  /// Indicate we have rayleigh only atmosphere, i.e., we don't have any
  /// aerosol content.
  //-----------------------------------------------------------------------

  bool rayleigh_only_atmosphere() const
  {
    return !aerosol || aerosol->number_particle() == 0;
  }

  void attach_children_to_sv(StateVector& statev);
  std::vector<boost::shared_ptr<GenericObject>> subobject_list() const override
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    if(absorber)
      res.emplace_back(absorber);
    if(pressure)
      res.emplace_back(pressure);
    if(temperature)
      res.emplace_back(temperature);
    if(aerosol)
      res.emplace_back(aerosol);
    if(rh)
      res.emplace_back(rh);
    if(ground_ptr)
      res.emplace_back(ground_ptr);
    if(rayleigh)
      res.emplace_back(rayleigh);
    if(surface_temp)
      res.emplace_back(surface_temp);
    if(constant)
      res.emplace_back(constant);
    for(const auto& i : alt)
      res.emplace_back(i);
    return res;
  }

private:
  boost::shared_ptr<Absorber> absorber;
  boost::shared_ptr<Pressure> pressure;
  boost::shared_ptr<Temperature> temperature;
  boost::shared_ptr<Aerosol> aerosol;
  boost::shared_ptr<RelativeHumidity> rh;
  boost::shared_ptr<Ground> ground_ptr;
  boost::shared_ptr<Rayleigh> rayleigh;
  boost::shared_ptr<SurfaceTemperature> surface_temp;
  boost::shared_ptr<Constant> constant;

  // The Altitude and Gravity constants depend on the specific
  // spectrometer we are using, because they see different ground
  // locations and this location enters into the hydrostatic equations
  // that determine the gravity and altitude constants.
  std::vector<boost::shared_ptr<Altitude>> alt;
  int sv_jac_size;

  // We cache the last calculation of these values
  // Keeping these around to reuse helps since
  // its almost certain each subsequent calculation
  // will have the same size, meaning the .resize operation
  // has no work to do and no new memory has to be allocated
  mutable double wn_tau_cache;
  mutable int spec_index_tau_cache;
  mutable ArrayAd<double, 1> omega, taur, frac_ray, tau;
  mutable ArrayAd<double, 1> totaltaug;
  mutable ArrayAd<double, 2> frac_aer;
  mutable ArrayAd<double, 2> intermediate_v;
  mutable int nlay;

  // Items that might need to be cached for access
  // outside of say the radiative transfer loop, without
  // causing everything else to be recalculated
  boost::shared_ptr<ArrayAdCache<double, double, 1>> totaltaug_cache;

  void initialize();
  void calc_rt_parameters(double wn, const ArrayAd<double, 2>& iv) const;
  void calc_intermediate_variable(double wn, int spec_index) const;
  bool fill_cache(double wn, int spec_index) const;
  ArrayAd<double, 3> scattering_moment_common(double wn, int nummom,
                                              int numscat) const;
};
}
