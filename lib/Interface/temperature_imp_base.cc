#include "temperature_imp_base.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

SUB_STATE_VECTOR_ARRAY_SERIALIZE(Temperature, SubStateVectorArrayTemperature);

template<class Archive>
void TemperatureImpBaseCache::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  // CalculationCache has no serialize() of its own (it uses
  // CacheInvalidatedObserver's), so naming it as the base registers no
  // cast to GenericObject: register ours, for writing through a
  // GenericObject pointer.
  FP_GENERIC_BASE(TemperatureImpBaseCache);
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(CalculationCache);
}

template<class Archive>
void TemperatureImpBase::serialize(Archive& ar,
                                   [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(SubStateVectorArrayTemperature) &
      FP_NVP(cache) & FP_NVP(press);
}

FP_IMPLEMENT(TemperatureImpBase);
FP_IMPLEMENT(TemperatureImpBaseCache);

void TemperatureImpBaseCache::fill_cache(const TemperatureImpBase& T)
{
  T.calc_temperature_grid();
}
