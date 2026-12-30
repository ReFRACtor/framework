#pragma once
#include "temperature.h"
#include "sub_state_vector_array.h"
#include "calculation_cache.h"
#include <boost/function.hpp>

namespace FullPhysics {
class TemperatureImpBase;
class TemperatureImpBaseCache : public CalculationCache<TemperatureImpBase> {
public:
  TemperatureImpBaseCache() = default;
  void fill_cache(const TemperatureImpBase& T) override;

  //-----------------------------------------------------------------------
  /// The cached temperature grid. This should be filled in by derived classes
  /// when calc_temperature_grid() is called. This should map pressure
  /// in Pascal to Temperature in Kelvin.
  //-----------------------------------------------------------------------
  boost::function<AutoDerivative<double>(AutoDerivative<double>)> tgrid;
private:
  FP_SERIALIZABLE();
};

/****************************************************************/ /**
  As a design principle, we have each base class with the absolutely
  minimum interface needed for use from the rest of the system. This
  allows us to support any future code that supports this minimum 
  interface.
  
  However, almost always you will want to derive from this class 
  instead. See PressureImpBase for a more complete discussion of this.
*******************************************************************/
class TemperatureImpBase : public SubStateVectorArray<Temperature> {
public:
  AutoDerivativeWithUnit<double>
  temperature(const AutoDerivativeWithUnit<double>& Press) const override
  {
    if(!pressure_cache.cache_valid_flag())
      cache.invalidate_cache();
    cache.fill_cache_if_needed(*this);
    pressure_cache.cache_valid_flag(true);
    return AutoDerivativeWithUnit<double>(
        cache.tgrid(Press.convert(units::Pa).value), units::K);
  }

  void update_sub_state_hook() override { cache.invalidate_cache(); }
  void print(std::ostream& Os) const override { Os << "TemperatureImpBase"; }
protected:
  friend TemperatureImpBaseCache;
  mutable TemperatureImpBaseCache cache;

  //-----------------------------------------------------------------------
  /// Derived classes should provide a function to fill in tgrid when this is
  /// called.
  //-----------------------------------------------------------------------

  virtual void calc_temperature_grid() const = 0;

  //-----------------------------------------------------------------------
  /// Initialize object.
  //-----------------------------------------------------------------------

  void init(const blitz::Array<double, 1>& Coeff,
            const boost::shared_ptr<Pressure>& Press,
            boost::shared_ptr<StateMapping> Map =
                boost::make_shared<StateMappingLinear>())

  {
    SubStateVectorArray<Temperature>::init(Coeff, Map);
    press = Press;
    watch_pressure();
  }

  //-----------------------------------------------------------------------
  /// Default constructor, derived class should call init if they use this
  /// constructor.
  //-----------------------------------------------------------------------

  TemperatureImpBase() = default;

  //-----------------------------------------------------------------------
  /// Constructor that sets the coefficient() values.
  //-----------------------------------------------------------------------
  TemperatureImpBase(const blitz::Array<double, 1>& Coeff,
                     const boost::shared_ptr<Pressure>& Press,
                     boost::shared_ptr<StateMapping> Map =
                         boost::make_shared<StateMappingLinear>())
  {
    init(Coeff, Press, Map);
  }

  boost::shared_ptr<Pressure> press;
private:
  // Told by the pressure when it changes: the cached grid depends on its
  // levels. Not in the archive. (cache itself can't be used for this: the
  // archive would reach it by the pressure's pointer before it is written
  // as a member.)
  mutable CacheInvalidatedObserver pressure_cache;
  void watch_pressure()
  {
    if(press)
      press->add_cache_invalidated_observer(pressure_cache);
  }
  FP_SERIALIZABLE_WITH_SPLIT();
};
using SubStateVectorArrayTemperature = SubStateVectorArray<Temperature>;
}
FP_EXPORT_KEY(TemperatureImpBase);
FP_EXPORT_KEY(TemperatureImpBaseCache);
FP_EXPORT_KEY(SubStateVectorArrayTemperature);
