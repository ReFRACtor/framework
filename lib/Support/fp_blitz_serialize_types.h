#pragma once
// framework's own element types for blitz::Array serialization (see
// FP_BLITZ_SERIALIZE_TYPES in blitz_array_serialize_support.h, which
// includes this file).
//
// X(T, R) for each class T, R the highest rank (2 or 5). Declaring the
// classes is enough here; blitz_array_serialize_support.cc includes
// FP_BLITZ_SERIALIZE_PROJECT_INCLUDE, which defines them.

namespace FullPhysics {
template<class T> class AutoDerivative;
}

#define FP_BLITZ_SERIALIZE_PROJECT_TYPES(X)                                    \
  X(FullPhysics::AutoDerivative<double>, 5)
#define FP_BLITZ_SERIALIZE_PROJECT_INCLUDE "auto_derivative.h"
