#ifndef AUTO_DERIVATIVE_WITH_UNIT_H
#define AUTO_DERIVATIVE_WITH_UNIT_H
#include "printable.h"
#include "auto_derivative.h"
#include "double_with_unit.h"
#include "unit.h"

namespace FullPhysics {
/****************************************************************/ /**
  This is a AutoDerivative that also has units associated with it.
  This is a simple structure that just keeps these two things
  together. 
*******************************************************************/

template<class T>
class AutoDerivativeWithUnit
  : public Printable<AutoDerivativeWithUnit<T>>,
    boost::field_operators<AutoDerivativeWithUnit<T>> {
public:
  AutoDerivativeWithUnit() = default;
  AutoDerivativeWithUnit(const AutoDerivative<T>& V, const Unit& U)
    : value(V), units(U)
  {
  }
  AutoDerivativeWithUnit(const AutoDerivative<T>& V, const std::string& U)
    : value(V), units(U)
  {
  }
  // NOLINTNEXTLINE(google-explicit-constructor)
  AutoDerivativeWithUnit(const AutoDerivative<T>& V)
    : value(V), units(units::dimensionless)
  {
  }
  // NOLINTNEXTLINE(google-explicit-constructor)
  AutoDerivativeWithUnit(const T& V) : value(V), units(units::dimensionless) {}
  // NOLINTNEXTLINE(google-explicit-constructor)
  AutoDerivativeWithUnit(const DoubleWithUnit& V)
    : value(V.value), units(V.units)
  {
  }
  AutoDerivative<T> value;
  Unit units;

  //-----------------------------------------------------------------------
  /// Basic math operators for class.
  //-----------------------------------------------------------------------

  AutoDerivativeWithUnit<T>& operator*=(const AutoDerivativeWithUnit<T>& D)
  {
    value *= D.value;
    units *= D.units;
    return *this;
  }
  AutoDerivativeWithUnit<T>& operator/=(const AutoDerivativeWithUnit<T>& D)
  {
    value /= D.value;
    units /= D.units;
    return *this;
  }
  AutoDerivativeWithUnit<T>& operator+=(const AutoDerivativeWithUnit<T>& D)
  {
    value += D.value * FullPhysics::conversion(D.units, units);
    return *this;
  }
  AutoDerivativeWithUnit<T>& operator-=(const AutoDerivativeWithUnit<T>& D)
  {
    value -= D.value * FullPhysics::conversion(D.units, units);
    return *this;
  }

  //-----------------------------------------------------------------------
  /// Convert to the given units.
  //-----------------------------------------------------------------------

  AutoDerivativeWithUnit<T> convert(const Unit& R) const
  {
    return AutoDerivativeWithUnit<T>(value * FullPhysics::conversion(units, R),
                                     R);
  }

  void print(std::ostream& Os) const { Os << value << " " << units.name(); }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
using AutoDerivativeWithUnitDouble = AutoDerivativeWithUnit<double>;
}
FP_EXPORT_KEY(AutoDerivativeWithUnitDouble);
#endif
