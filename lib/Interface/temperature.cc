#include "temperature.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void Temperature::serialize(Archive& ar,
                            [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateVectorObserver) &
      BOOST_SERIALIZATION_BASE_OBJECT_NVP(ObservableTemperature);
}

FP_IMPLEMENT(Temperature);
FP_OBSERVER_SERIALIZE(Temperature);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(Temperature)
REGISTER_LUA_END()
// clang-format on
#endif

//-----------------------------------------------------------------------
/// Return temperature at the pressure grid.
//-----------------------------------------------------------------------

ArrayAdWithUnit<double, 1>
Temperature::temperature_grid(const Pressure& P,
                              Pressure::PressureGridType Gtype) const
{
  ArrayAdWithUnit<double, 1> pgrid = P.pressure_grid(Gtype);
  blitz::Array<AutoDerivative<double>, 1> res(pgrid.rows());
  Unit u = temperature(pgrid(0)).units;
  for(int i = 0; i < res.rows(); ++i)
    res(i) = temperature(pgrid(i)).convert(u).value;
  return ArrayAdWithUnit<double, 1>(ArrayAd<double, 1>(res), u);
}
