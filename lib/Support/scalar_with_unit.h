#pragma once
#include "printable.h"
#include "unit.h"
#include <cmath>

namespace FullPhysics {
class SpectralDomain;
/****************************************************************/ /**
  We frequently have a scalar with units associated with it. This is a
  simple structure that just keeps these two things together.
*******************************************************************/
template<class T>
class ScalarWithUnit : public Printable<ScalarWithUnit<T>>,
                       boost::ordered_field_operators<ScalarWithUnit<T>> {
public:
  ScalarWithUnit() = default;
  ScalarWithUnit(T V, const Unit& U) : value(V), units(U) {}
  ScalarWithUnit(T V, const std::string& U) : value(V), units(U) {}
  // NOLINTNEXTLINE(google-explicit-constructor)
  ScalarWithUnit(T V) : value(V), units(units::dimensionless) {}
  T value = 0;
  Unit units;

  //-----------------------------------------------------------------------
  /// Basic math operators for class.
  //-----------------------------------------------------------------------
  ScalarWithUnit<T>& operator*=(const ScalarWithUnit<T>& D)
  {
    value *= D.value;
    units *= D.units;
    return *this;
  }
  ScalarWithUnit<T>& operator/=(const ScalarWithUnit<T>& D)
  {
    value /= D.value;
    units /= D.units;
    return *this;
  }
  ScalarWithUnit<T>& operator+=(const ScalarWithUnit<T>& D)
  {
    value += static_cast<T>(D.value * FullPhysics::conversion(D.units, units));
    return *this;
  }
  ScalarWithUnit<T>& operator-=(const ScalarWithUnit<T>& D)
  {
    value -= static_cast<T>(D.value * FullPhysics::conversion(D.units, units));
    return *this;
  }

  //-----------------------------------------------------------------------
  /// Convert to the given units.
  //-----------------------------------------------------------------------

  ScalarWithUnit<T> convert(const Unit& R) const
  {
    return ScalarWithUnit<T>(
        static_cast<T>(value * FullPhysics::conversion(units, R)), R);
  }

  //-----------------------------------------------------------------------
  /// We often need to handle conversion from wavenumber to/from
  /// wavelength. This is either a normal conversion of the units before
  /// and after match in the power of length (so cm^-1 to m^-1), or do
  /// an inversion. Since we do this often enough, it is worth having a
  /// function that handles this logic.
  //-----------------------------------------------------------------------

  ScalarWithUnit<T> convert_wave(const Unit& R) const
  {
    if(units.is_commensurate(R))
      return convert(R);
    else
      return (1.0 / *this).convert(R);
  }

  ScalarWithUnit<T> convert_wave(const Unit& R,
                                 const SpectralDomain& Pixel_grid) const;

  void print(std::ostream& Os) const { Os << value << " " << units.name(); }
};

//-----------------------------------------------------------------------
// Compare ScalarWithUnits
///
/// We define <=, >= and > in terms of this operator.
//-----------------------------------------------------------------------
template<class T>
inline bool operator<(const FullPhysics::ScalarWithUnit<T>& A,
                      const FullPhysics::ScalarWithUnit<T>& B)
{
  return A.value < B.convert(A.units).value;
}

/// We define != in terms of this operator.
//-----------------------------------------------------------------------
template<class T>
inline bool operator==(const FullPhysics::ScalarWithUnit<T>& A,
                       const FullPhysics::ScalarWithUnit<T>& B)
{
  return A.value == B.convert(A.units).value;
}

}

//-----------------------------------------------------------------------
/// Math functions.
//-----------------------------------------------------------------------
// In namespace std for Blitz's array expressions, see auto_derivative.h
// NOLINTBEGIN(bugprone-std-namespace-modification)
namespace std {
// Math functions are in std:: namespace.
template<class T>
inline FullPhysics::ScalarWithUnit<T>
floor(const FullPhysics::ScalarWithUnit<T>& x)
{
  return FullPhysics::ScalarWithUnit<T>(::floor(x.value), x.units);
}

template<class T>
inline FullPhysics::ScalarWithUnit<T>
ceil(const FullPhysics::ScalarWithUnit<T>& x)
{
  return FullPhysics::ScalarWithUnit<T>(::ceil(x.value), x.units);
}

template<class T>
inline FullPhysics::ScalarWithUnit<T>
round(const FullPhysics::ScalarWithUnit<T>& x)
{
  return FullPhysics::ScalarWithUnit<T>(::round(x.value), x.units);
}

template<class T>
inline FullPhysics::ScalarWithUnit<T>
min(const FullPhysics::ScalarWithUnit<T>& x,
    const FullPhysics::ScalarWithUnit<T>& y)
{
  return FullPhysics::ScalarWithUnit<T>(
      std::min(x.value, y.convert(x.units).value), x.units);
}

template<class T>
inline FullPhysics::ScalarWithUnit<T>
max(const FullPhysics::ScalarWithUnit<T>& x,
    const FullPhysics::ScalarWithUnit<T>& y)
{
  return FullPhysics::ScalarWithUnit<T>(
      std::max(x.value, y.convert(x.units).value), x.units);
}

}
// NOLINTEND(bugprone-std-namespace-modification)
