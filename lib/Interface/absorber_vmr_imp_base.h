#pragma once
#include "absorber_vmr.h"
#include "sub_state_vector_array.h"
#include "state_mapping_linear.h"
#include <boost/function.hpp>

namespace FullPhysics {
/****************************************************************/ /**
  As a design principle, we have each base class with the absolutely
  minimum interface needed for use from the rest of the system. This
  allows us to support any future code that supports this minimum 
  interface.
  
  However, almost always you will want to derive from this class 
  instead. See PressureImpBase for a more complete discussion of this.
*******************************************************************/
class AbsorberVmrImpBase : public SubStateVectorArray<AbsorberVmr> {
public:
  std::string gas_name() const override { return gas_name_; }
  AutoDerivative<double>
  volume_mixing_ratio(const AutoDerivative<double>& P) const override
  {
    fill_cache();
    return vmr(P);
  }
  void update_sub_state_hook() override { cache_stale = true; }
  void print(std::ostream& Os) const override { Os << "AbsorberVmrImpBase"; }
protected:
  //-----------------------------------------------------------------------
  /// If this is true, the recalculate the vmr the next time we
  /// need it.
  //-----------------------------------------------------------------------
  mutable bool cache_stale = false;

  //-----------------------------------------------------------------------
  /// The cached volumn mixing ration. This should be filled in by
  /// derived classes when calc_vmr() is called.
  //-----------------------------------------------------------------------
  mutable boost::function<AutoDerivative<double>(AutoDerivative<double>)> vmr;

  //-----------------------------------------------------------------------
  /// Derived classes should provide a function to fill in vmr when this is
  /// called.
  //-----------------------------------------------------------------------
  virtual void calc_vmr() const = 0;

  //-----------------------------------------------------------------------
  /// Initialize object.
  //-----------------------------------------------------------------------

  void init(const std::string Gas_name, const blitz::Array<double, 1>& Coeff,
            const boost::shared_ptr<Pressure>& Mapped_Press,
            boost::shared_ptr<StateMapping> in_map =
                boost::make_shared<StateMappingLinear>())
  {
    cache_stale = true;
    gas_name_ = Gas_name;
    mapped_pressure = Mapped_Press;
    watch_pressure();
    SubStateVectorArray<AbsorberVmr>::init(Coeff, in_map);
  }

  //-----------------------------------------------------------------------
  /// Default constructor, derived class should call init if they use this
  /// constructor.
  //-----------------------------------------------------------------------

  AbsorberVmrImpBase() : cache_stale(true) {}

  //-----------------------------------------------------------------------
  /// Constructor that sets the coefficient() values.
  //-----------------------------------------------------------------------
  AbsorberVmrImpBase(const std::string& Gas_name,
                     const blitz::Array<double, 1>& Coeff,
                     const boost::shared_ptr<Pressure>& Mapped_Press,
                     boost::shared_ptr<StateMapping> in_map =
                         boost::make_shared<StateMappingLinear>())
  {
    init(Gas_name, Coeff, Mapped_Press, in_map);
  }
protected:
  boost::shared_ptr<Pressure> mapped_pressure;
private:
  void fill_cache() const
  {
    if(cache_stale || !pressure_cache.cache_valid_flag())
      calc_vmr();
    cache_stale = false;
    pressure_cache.cache_valid_flag(true);
  }
  std::string gas_name_;
  // Told by the pressure when it changes: the cached values depend on its
  // levels. Not in the archive.
  mutable CacheInvalidatedObserver pressure_cache;
  void watch_pressure()
  {
    if(mapped_pressure)
      mapped_pressure->add_cache_invalidated_observer(pressure_cache);
  }
  FP_SERIALIZABLE_WITH_SPLIT();
};
using SubStateVectorArrayAbsorberVmr = SubStateVectorArray<AbsorberVmr>;
}

FP_EXPORT_KEY(AbsorberVmrImpBase);
FP_EXPORT_KEY(SubStateVectorArrayAbsorberVmr);
