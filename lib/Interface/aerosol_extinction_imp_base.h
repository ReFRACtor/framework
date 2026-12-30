#pragma once
#include "aerosol_extinction.h"
#include "sub_state_vector_array.h"
#include "state_mapping_linear.h"

namespace FullPhysics {
/****************************************************************/ /**
  As a design principle, we have each base class with the absolutely
  minimum interface needed for use from the rest of the system. This
  allows us to support any future code that supports this minimum 
  interface.
  
  However, almost always you will want to derive from this class 
  instead. See PressureImpBase for a more complete discussion of this.
*******************************************************************/
class AerosolExtinctionImpBase : public SubStateVectorArray<AerosolExtinction> {
public:
  std::string aerosol_name() const override { return aerosol_name_; }
  virtual ArrayAd<double, 1> aerosol_extinction(
      Pressure::PressureGridType Gtype = Pressure::INCREASING_PRESSURE) const;
  AutoDerivative<double> extinction_for_layer(int i) const override;
  void update_sub_state_hook() override { cache_stale = true; }

  //-----------------------------------------------------------------------
  /// A short name representing the type of extinction model being
  /// implemented
  //-----------------------------------------------------------------------
  virtual std::string model_short_name() const = 0;
  void print(std::ostream& Os) const override
  {
    Os << "AerosolExtinctionImpBase";
  }

  //-----------------------------------------------------------------------
  /// Returns the value of the coefficients used to generate the aerosol
  /// extinction as they are retrieved, before the state
  /// mapping (e.g. the logarithm of the extinction). aerosol_extinction() and
  /// extinction_for_layer() give the extinction itself.
  //-----------------------------------------------------------------------

  blitz::Array<double, 1> aerosol_parameter() const
  {
    return coefficient().value();
  }

  //-----------------------------------------------------------------------
  /// Returns the uncertainty of aerosol_parameter(), so before the state
  /// mapping too
  //-----------------------------------------------------------------------

  blitz::Array<double, 1> aerosol_parameter_uncertainty() const
  {
    // 0 for the coefficients without a covariance (all of them before
    // one is set)
    blitz::Array<double, 1> uncert(coefficient().rows());
    uncert = 0.0;
    for(int i = 0; i < sv_cov_sub.rows(); i++)
      uncert(i) = (sv_cov_sub(i, i) > 0 ? sqrt(sv_cov_sub(i, i)) : 0.0);
    return uncert;
  }

protected:
  //-----------------------------------------------------------------------
  /// If this is true, the recalculate the vmr the next time we
  /// need it.
  //-----------------------------------------------------------------------
  mutable bool cache_stale;

  //-----------------------------------------------------------------------
  /// The cached aerosol extinction for each level. This should be
  /// filled in by derived classes when calc_aerosol_extinction() is called.
  //-----------------------------------------------------------------------
  mutable ArrayAd<double, 1> aext;

  //-----------------------------------------------------------------------
  /// Derived classes should provide a function to fill in vmr when this is
  /// called.
  //-----------------------------------------------------------------------
  virtual void calc_aerosol_extinction() const = 0;

  //-----------------------------------------------------------------------
  /// Total aerosol optical depth of the extinction values in aext.
  //-----------------------------------------------------------------------
  virtual AutoDerivative<double> total_aod() const
  {
    ArrayAd<double, 1> pressure_grid = press->pressure_grid().value;
    AutoDerivative<double> tot_aod = 0.0;
    for(int layer_idx = 0; layer_idx < press->number_layer(); layer_idx++) {
      AutoDerivative<double> delta_press =
          (pressure_grid(layer_idx + 1) - pressure_grid(layer_idx)) / 2.0;
      tot_aod += (delta_press * (aext(layer_idx) + aext(layer_idx + 1)));
    }
    return tot_aod;
  }

  //-----------------------------------------------------------------------
  /// Initialize object.
  //-----------------------------------------------------------------------

  void init(const std::string Aerosol_name,
            const blitz::Array<double, 1>& Coeff,
            const boost::shared_ptr<Pressure>& Press,
            boost::shared_ptr<StateMapping> in_map =
                boost::make_shared<StateMappingLinear>())
  {
    SubStateVectorArray<AerosolExtinction>::init(Coeff, in_map);
    aerosol_name_ = Aerosol_name;
    press = Press;
    watch_pressure();
  }

  //-----------------------------------------------------------------------
  /// Default constructor, derived class should call init if they use this
  /// constructor.
  //-----------------------------------------------------------------------

  AerosolExtinctionImpBase() : cache_stale(true) {}

  //-----------------------------------------------------------------------
  /// Constructor that sets the coefficient() values.
  //-----------------------------------------------------------------------
  AerosolExtinctionImpBase(const std::string& Aerosol_name,
                           const blitz::Array<double, 1>& Coeff,
                           const boost::shared_ptr<Pressure>& Press,
                           boost::shared_ptr<StateMapping> in_map =
                               boost::make_shared<StateMappingLinear>())
    : cache_stale(true)
  {
    init(Aerosol_name, Coeff, Press, in_map);
  }
protected:
  boost::shared_ptr<Pressure> press;
private:
  void fill_cache() const
  {
    if(cache_stale || !pressure_cache.cache_valid_flag()) {
      aext.resize_number_variable(coeff.number_variable());
      aext.jacobian() = 0;
      calc_aerosol_extinction();
    }
    cache_stale = false;
    pressure_cache.cache_valid_flag(true);
  }
  std::string aerosol_name_;
  // Told by the pressure when it changes: the cached values depend on its
  // levels. Not in the archive.
  mutable CacheInvalidatedObserver pressure_cache;
  void watch_pressure()
  {
    if(press)
      press->add_cache_invalidated_observer(pressure_cache);
  }
  FP_SERIALIZABLE_WITH_SPLIT();
};
using SubStateVectorArrayAerosolExtinction =
    SubStateVectorArray<AerosolExtinction>;
}

FP_EXPORT_KEY(AerosolExtinctionImpBase);
FP_EXPORT_KEY(SubStateVectorArrayAerosolExtinction);
