#pragma once

#include <algorithm>
#include <math.h>

#include "unit.h"
#include "double_with_unit.h"

namespace FullPhysics {

inline DoubleWithUnit
scattering_angle(const DoubleWithUnit& observation_zenith_angle,
                 const DoubleWithUnit& solar_zenith_angle,
                 const DoubleWithUnit& relative_azimuth_angle)
{
  double vza_rad = observation_zenith_angle.convert(units::rad).value;
  double sza_rad = solar_zenith_angle.convert(units::rad).value;
  double raz_rad = relative_azimuth_angle.convert(units::rad).value;

  double temp1 = -1.0 * cos(vza_rad) * cos(sza_rad);
  double temp2 = sqrt(1.0 - cos(vza_rad) * cos(vza_rad));
  double temp3 = sqrt(1.0 - cos(sza_rad) * cos(sza_rad));
  double temp4 = cos(raz_rad);
  // Rounding can take the cosine past 1 (exact backscatter), where acos
  // is NaN
  double sca_rad = std::clamp(temp1 + temp2 * temp3 * temp4, -1.0, 1.0);
  double sca_deg = 180.0 * (1.0 - acos(sca_rad) / units::pi);

  return DoubleWithUnit(sca_deg, units::deg);
}
}
