#pragma once
#include <blitz/array.h>

namespace FullPhysics {
/****************************************************************/ /**
  This class provides the Rayleigh Greek Moments. This is really just
  a constant, but we put this in a central class to have the code for
  this in one place.

  The array is calculated once, with the depolarization factor of the
  first call: a later call with another factor gets the first one's
  array.

  Thread safety: the first call fills a static array without a lock, so
  it has to finish before another thread calls. After that any number of
  threads can read it.
*******************************************************************/
class RayleighGreekMoment {
public:
  static const blitz::Array<double, 2>&
  array(double depolar_fact =
            0.02790 // depolarization factor; for air is 0.02790 (young, 1980)
  );
};
}
