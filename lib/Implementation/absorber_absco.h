#ifndef ABSORBER_ABSCO_H
#define ABSORBER_ABSCO_H
#include "absorber.h"
#include "absorber_vmr.h"
#include "state_vector.h"
#include "pressure.h"
#include "absco.h"
#include "temperature.h"
#include "altitude.h"
#include "constant.h"
#include "fp_exception.h"
#include "fp_gsl_integrate.h"
#include <vector>

namespace FullPhysics {
/****************************************************************/ /**
  This class maintains the absorber portion of the state. This
  particular implementation uses the GasAbsorption classes for 
  calculating the gas absorption (e.g, the Absco tables).
*******************************************************************/

class AbsorberAbsco : virtual public Absorber,
                      public Observer<AbsorberVmr>,
                      public Observer<Pressure>,
                      public Observer<Temperature>,
                      public Observer<Altitude> {
public:
  AbsorberAbsco(
      const std::vector<boost::shared_ptr<AbsorberVmr>> Vmr,
      const boost::shared_ptr<Pressure>& Press,
      const boost::shared_ptr<Temperature>& Temp,
      const std::vector<boost::shared_ptr<Altitude>>& Alt,
      const std::vector<boost::shared_ptr<GasAbsorption>>& Gas_absorption,
      const boost::shared_ptr<Constant>& C, int Nsub = 10);
  ~AbsorberAbsco() override = default;
  // We use attach_notify to directly attach the various object that
  // AbsorberAbsco contains. This means we don't need to do anything with
  // changes to the StateVector in this class, it is already handled
  // by the objects we contain.
  void notify_update([[maybe_unused]] const StateVector& Sv) override
  {
    notify_update_do(*this);
  }
  int number_species() const override { return static_cast<int>(vmr.size()); }
  virtual int number_spectrometer() const
  {
    return static_cast<int>(alt.size());
  }
  virtual int number_layer() const { return press->number_layer(); }
  std::string gas_name(int Species_index) const override
  {
    range_check(Species_index, 0, number_species());
    return vmr[static_cast<std::size_t>(Species_index)]->gas_name();
  }

  //-----------------------------------------------------------------------
  /// For performance, we cache some data as we calculate it. This
  /// becomes stale when the pressure is changed, so we observe press
  /// and mark the cache when it changes.
  //-----------------------------------------------------------------------

  void notify_update([[maybe_unused]] const Pressure& P) override
  {
    cache_tau_gas_stale = true;
    notify_update_do(*this);
  }
  void notify_update([[maybe_unused]] const Temperature& T) override
  {
    cache_tau_gas_stale = true;
    notify_update_do(*this);
  }
  void notify_update([[maybe_unused]] const Altitude& A) override
  {
    cache_tau_gas_stale = true;
    notify_update_do(*this);
  }
  void notify_update([[maybe_unused]] const AbsorberVmr& A) override
  {
    cache_tau_gas_stale = true;
    notify_update_do(*this);
  }
  ArrayAd<double, 2> optical_depth_each_layer(double wn,
                                              int spec_index) const override;
  virtual blitz::Array<double, 2>
  optical_depth_each_layer_nder(double wn, int spec_index) const;
  virtual ArrayAdWithUnit<double, 1> specific_humidity_layer() const;
  virtual ArrayAdWithUnit<double, 1>
  dry_air_number_density_layer(int spec_index) const;
  ArrayAdWithUnit<double, 1>
  total_air_number_density_layer(int spec_index) const override;
  virtual ArrayAdWithUnit<double, 1>
  wet_air_number_density_layer(int spec_index) const;

  virtual ArrayAd<double, 1>
  pressure_weighting_function_layer(int spec_index) const;
  virtual ArrayAd<double, 1>
  pressure_weighting_function_grid(int spec_index) const;

  virtual ArrayAdWithUnit<double, 1>
  gas_column_thickness_layer(int spec_index, const std::string& Gas_name) const;
  virtual AutoDerivativeWithUnit<double>
  gas_total_column_thickness(int spec_index, const std::string& Gas_name) const;
  ArrayAdWithUnit<double, 2>
  gas_number_density_layer(int spec_index) const override;

  //-----------------------------------------------------------------------
  /// This calculates the gas column, e.g., XCO2. This is the dry air
  /// mole fraction of the gas, see section 3.5.4 of the ATB
  ///
  /// We include the derivative of this with respect to the state vector.
  //-----------------------------------------------------------------------

  virtual AutoDerivative<double> xgas(int spec_index,
                                      const std::string& Gas_name) const;

  AutoDerivative<double>
  total_number_density(const std::string& Gas_name) const;
  AutoDerivative<double> average_vmr(const std::string& Gas_name) const;

  void print(std::ostream& Os) const override;
  boost::shared_ptr<AbsorberVmr>
  absorber_vmr(const std::string& Gas_name) const override;
  const Pressure& pressure() const { return *press; }

  boost::shared_ptr<GasAbsorption>
  gas_absorption_ptr(const std::string& Gas_name) const;

  //----------------------------------------------------------------
  /// Return the pressure we use for each sublayer. This is meant for
  /// diagnostic purposes.
  //----------------------------------------------------------------

  ArrayWithUnit<double, 1> pressure_sublayer() const
  {
    fill_tau_gas_cache();
    return psub;
  }

  ArrayAdWithUnit<double, 1> temperature_sublayer() const;
  ArrayAdWithUnit<double, 1> h2o_vmr_sublayer() const;
  ArrayAdWithUnit<double, 1> o2_vmr_sublayer() const;
  ArrayAdWithUnit<double, 1> gravity_sublayer(int Spec_index) const;
  ArrayAdWithUnit<double, 1> vmr_sublayer(const std::string& Gas_name) const;
  AutoDerivativeWithUnit<double>
  integrand_independent_wn(int Spec_index, int Species_index,
                           const DoubleWithUnit& P) const;
  double integrand(double wn, double p, int Spec_index,
                   int Species_index) const;
  double optical_depth_each_layer_direct_integrate(double wn, int Spec_index,
                                                   int Species_index,
                                                   int Layer_index,
                                                   double eps_abs = 0,
                                                   double eps_rel = 1e-3) const;
  blitz::Array<double, 2>
  optical_depth_each_layer_direct_integrate(double wn, int Spec_index,
                                            double eps_abs = 0,
                                            double eps_rel = 1e-3) const;
  std::vector<boost::shared_ptr<GenericObject>> subobject_list() const override
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    res.emplace_back(press);
    res.emplace_back(temp);
    for(const auto& i : alt)
      res.emplace_back(i);
    for(const auto& i : vmr)
      res.emplace_back(i);
    for(const auto& i : gas_absorption)
      res.emplace_back(i);
    res.emplace_back(c);
    return res;
  }

private:
  // Objects used to calculate the integrand
  boost::shared_ptr<Pressure> press;
  boost::shared_ptr<Temperature> temp;
  std::vector<boost::shared_ptr<Altitude>> alt;
  std::vector<boost::shared_ptr<AbsorberVmr>> vmr;
  std::vector<boost::shared_ptr<GasAbsorption>> gas_absorption;

  // Used for optical_depth_each_layer_direct_integrate. We don't use
  // this function when using AbsorberAbsco normally, but this is a
  // useful test function to see how well our approximate integral in
  // optical_depth_each_layer is working.
  GslIntegrate intg;

  // The species index that corresponds to water.
  int h2o_index = 0;

  // The species index that corresponds to O2.
  int o2_index = 0;

  // Constants used to get things like avogadro_constant and
  // molar_weight_water.
  boost::shared_ptr<Constant> c;

  // Number of sub layers to use in gas calculation.
  int nsub = 0;

  // Cache a good portion of the tau_gas calculation, everything that
  // is not dependent on wn.

  mutable bool cache_tau_gas_stale; // Indicate if cache data is stale
  mutable std::vector<boost::shared_ptr<AbscoInterpolator>> absco_interp;
  // Used to quickly get absorption
  // coefficients for integral
  mutable ArrayAdWithUnit<double, 1> pgrid;
  // Pressure grid on each level.
  mutable ArrayWithUnit<double, 1> psub;
  // Pressures that we calculate
  // integrand on
  mutable std::vector<blitz::Range> layer_range;
  // For each layer, give the Range in
  // psub that fits in that layer.
  mutable std::vector<ArrayWithUnit<double, 1>> weight;
  // Weight for each layer.
  mutable ArrayAdWithUnit<double, 3> integrand_independent_wn_sub;
  // This is the integrand independent
  // of wavenumber wn at each psub.
  // This is indexed by Spec_index,
  // Species_index, sublayer index

  // The various jacobians we need to track tend to be fairly
  // sparse. To speed up calculation, we use a spare implementation of
  // these arrays.

  // For each layer, store the nonzero columns, and the gradient of p1
  // and p2 compressed to those nonzero columns.
  mutable std::vector<std::vector<int>> pressure_nonzero_column;
  mutable std::vector<blitz::Array<double, 1>> p1_grad;
  mutable std::vector<blitz::Array<double, 1>> p2_grad;

  // Same thing for integrand_independent_wn_sub
  mutable std::vector<std::vector<int>> integrand_nonzero_column;
  mutable std::vector<blitz::Array<double, 4>> integrand_jac;

  // And for Absco (only Absco is not by layer)
  mutable std::vector<int> absco_nonzero_column;

  // Scratch variable used to calculate taug. We keep this around so
  // we don't keep recreating the Array (so this is to improve performance)
  mutable ArrayAd<double, 2> taug;

  blitz::Array<double, 2> tau_gas_nder(double wn, int spec_index) const;
  ArrayAd<double, 2> tau_gas_der(double wn, int spec_index) const;
  void fill_tau_gas_cache() const;
  void create_sublayer() const;

  // Short functions to get the temperature, gravity, and mixing
  // levels at a particular pressure. Since we use these in a few
  // places, it is worth wrapping up into shorter functions rather
  // than repeating thing code in multiple places.
  AutoDerivativeWithUnit<double> temp_func(const DoubleWithUnit& P) const
  {
    return temp->temperature(AutoDerivativeWithUnit<double>(P.value, P.units));
  }
  AutoDerivativeWithUnit<double> h2o_vmr_func(const DoubleWithUnit& P) const
  {
    if(h2o_index < 0)
      return AutoDerivativeWithUnit<double>(0, units::dimensionless);
    else
      return AutoDerivativeWithUnit<double>(
          vmr[static_cast<std::size_t>(h2o_index)]->volume_mixing_ratio(
              P.convert(Unit("Pa")).value),
          units::dimensionless);
  }
  AutoDerivativeWithUnit<double> o2_vmr_func(const DoubleWithUnit& P) const
  {
    if(o2_index < 0)
      return AutoDerivativeWithUnit<double>(0, units::dimensionless);
    else
      return AutoDerivativeWithUnit<double>(
          vmr[static_cast<std::size_t>(o2_index)]->volume_mixing_ratio(
              P.convert(Unit("Pa")).value),
          units::dimensionless);
  }
  AutoDerivativeWithUnit<double> vmr_func(int Species_index,
                                          const DoubleWithUnit& P) const
  {
    return AutoDerivativeWithUnit<double>(
        vmr[static_cast<std::size_t>(Species_index)]->volume_mixing_ratio(
            P.convert(Unit("Pa")).value),
        units::dimensionless);
  }
  AutoDerivativeWithUnit<double> gravity_func(int Spec_index,
                                              const DoubleWithUnit& P) const
  {
    return alt[static_cast<std::size_t>(Spec_index)]->gravity(
        AutoDerivativeWithUnit<double>(P.value, P.units));
  }
  ArrayAdWithUnit<double, 2> subset_broadener(const ArrayAd<double, 2> bvmr,
                                              const Absco& a) const;
  AbsorberAbsco() : cache_tau_gas_stale(true) {}
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(AbsorberAbsco);
#endif
