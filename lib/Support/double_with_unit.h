#ifndef DOUBLE_WITH_UNIT_H
#define DOUBLE_WITH_UNIT_H
#include "printable.h"
#include "unit.h"
#include <cmath>

namespace FullPhysics {
class SpectralDomain;
/****************************************************************/ /**
  We frequently have a double with units associated with it. This is a
  simple structure that just keeps these two things together.
*******************************************************************/
class DoubleWithUnit : public Printable<DoubleWithUnit>,
                       boost::ordered_field_operators<DoubleWithUnit> {
public:
  DoubleWithUnit() = default;
  DoubleWithUnit(double V, const Unit& U) : value(V), units(U) {}
  DoubleWithUnit(double V, const std::string& U) : value(V), units(U) {}
  // NOLINTNEXTLINE(google-explicit-constructor)
  DoubleWithUnit(double V) : value(V), units(units::dimensionless) {}
  ~DoubleWithUnit() override = default;
  DoubleWithUnit(const DoubleWithUnit&) = default;
  DoubleWithUnit& operator=(const DoubleWithUnit&) = default;
  double value = 0.0;
  Unit units;

  //-----------------------------------------------------------------------
  /// Basic math operators for class.
  //-----------------------------------------------------------------------
  DoubleWithUnit& operator*=(const DoubleWithUnit& D)
  {
    value *= D.value;
    units *= D.units;
    return *this;
  }
  DoubleWithUnit& operator/=(const DoubleWithUnit& D)
  {
    value /= D.value;
    units /= D.units;
    return *this;
  }
  DoubleWithUnit& operator+=(const DoubleWithUnit& D)
  {
    value += D.value * FullPhysics::conversion(D.units, units);
    return *this;
  }
  DoubleWithUnit& operator-=(const DoubleWithUnit& D)
  {
    value -= D.value * FullPhysics::conversion(D.units, units);
    return *this;
  }

  //-----------------------------------------------------------------------
  /// Convert to the given units.
  //-----------------------------------------------------------------------

  DoubleWithUnit convert(const Unit& R) const
  {
    return DoubleWithUnit(value * FullPhysics::conversion(units, R), R);
  }

  //-----------------------------------------------------------------------
  /// We often need to handle conversion from wavenumber to/from
  /// wavelength. This is either a normal conversion of the units before
  /// and after match in the power of length (so cm^-1 to m^-1), or do
  /// an inversion. Since we do this often enough, it is worth having a
  /// function that handles this logic.
  //-----------------------------------------------------------------------

  DoubleWithUnit convert_wave(const Unit& R) const
  {
    if(units.is_commensurate(R))
      return convert(R);
    else
      return (1.0 / *this).convert(R);
  }

  DoubleWithUnit convert_wave(const Unit& R,
                              const SpectralDomain& Pixel_grid) const;

  void print(std::ostream& Os) const { Os << value << " " << units.name(); }

private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};

//-----------------------------------------------------------------------
// Compare DoubleWithUnits
///
/// We define <=, >= and > in terms of this operator.
//-----------------------------------------------------------------------
inline bool operator<(const FullPhysics::DoubleWithUnit& A,
                      const FullPhysics::DoubleWithUnit& B)
{
  return A.value < B.convert(A.units).value;
}

/// We define != in terms of this operator.
//-----------------------------------------------------------------------
inline bool operator==(const FullPhysics::DoubleWithUnit& A,
                       const FullPhysics::DoubleWithUnit& B)
{
  return A.value == B.convert(A.units).value;
}

}

//-----------------------------------------------------------------------
/// Math functions.
//-----------------------------------------------------------------------
// So that Blitz's array expressions find them
// NOLINTBEGIN(bugprone-std-namespace-modification)
namespace std {
// Math functions are in std:: namespace.
inline FullPhysics::DoubleWithUnit floor(const FullPhysics::DoubleWithUnit& x)
{
  return FullPhysics::DoubleWithUnit(::floor(x.value), x.units);
}

inline FullPhysics::DoubleWithUnit ceil(const FullPhysics::DoubleWithUnit& x)
{
  return FullPhysics::DoubleWithUnit(::ceil(x.value), x.units);
}

inline FullPhysics::DoubleWithUnit round(const FullPhysics::DoubleWithUnit& x)
{
  return FullPhysics::DoubleWithUnit(::round(x.value), x.units);
}

inline FullPhysics::DoubleWithUnit min(const FullPhysics::DoubleWithUnit& x,
                                       const FullPhysics::DoubleWithUnit& y)
{
  return FullPhysics::DoubleWithUnit(
      std::min(x.value, y.value * FullPhysics::conversion(y.units, x.units)),
      x.units);
}

inline FullPhysics::DoubleWithUnit max(const FullPhysics::DoubleWithUnit& x,
                                       const FullPhysics::DoubleWithUnit& y)
{
  return FullPhysics::DoubleWithUnit(
      std::max(x.value, y.value * FullPhysics::conversion(y.units, x.units)),
      x.units);
}

}
// NOLINTEND(bugprone-std-namespace-modification)

FP_EXPORT_KEY(DoubleWithUnit);

#endif
