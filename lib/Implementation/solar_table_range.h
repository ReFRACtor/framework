#pragma once
#include "fp_exception.h"
#include "unit.h"
#include <blitz/array.h>
#include <algorithm>
#include <cmath>
#include <string>

namespace FullPhysics {
/****************************************************************/ /**
  The range of wavenumber or wavelength a table of the solar spectrum
  covers. The classes that interpolate in such a table use this to
  refuse a point outside of it, where they would extrapolate from the
  last two points.

  A point may be outside by a relative 1e-5, which leaves room for
  rounding and for a Doppler shift (3 km/s).
*******************************************************************/

class SolarTableRange {
public:
  /// Range that isn't known, which allows every point
  SolarTableRange() = default;

  SolarTableRange(double X_min, double X_max)
    : is_known(true), x_min(X_min), x_max(X_max)
  {
  }

  explicit SolarTableRange(const blitz::Array<double, 1>& Grid)
  {
    if(Grid.rows() < 1)
      return;
    is_known = true;
    x_min = blitz::min(Grid);
    x_max = blitz::max(Grid);
  }

  //-----------------------------------------------------------------------
  /// Throw an exception if a point of X is outside of the table.
  //-----------------------------------------------------------------------

  void check(const blitz::Array<double, 1>& X, const Unit& X_unit,
             const std::string& Table_name) const
  {
    if(!is_known)
      return;
    const double tolerance = 1e-5;
    for(double x : X)
      // Written so that a NaN fails too
      if(!(x >= x_min - tolerance * std::abs(x_min) &&
           x <= x_max + tolerance * std::abs(x_max))) {
        Exception e;
        e << "The point " << x << " " << X_unit.name()
          << " is outside of the range of " << Table_name << ", " << x_min
          << " to " << x_max << " " << X_unit.name();
        throw e;
      }
  }
private:
  bool is_known = false;
  double x_min = 0, x_max = 0;
};
}
