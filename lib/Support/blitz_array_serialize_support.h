#pragma once
#include <blitz/array.h>

// Boost serialization of blitz::Array<T, N>, for *implementing* the
// serialization of classes with blitz arrays (as opposed to *using* the
// serialization).
#include "refractor_config.h"
#include <boost/serialization/split_free.hpp>
#include <string>

//-----------------------------------------------------------------------
/// The element types blitz::Array serialization supports, each with the
/// highest rank supported (ranks 1 to that). X(T, R) for each; R is 2 or
/// 5. blitz_array_serialize_support.cc instantiates save and load for
/// these, and serialize() below rejects anything else at compile time
/// (instead of a link error). To support another type of the standard
/// library or the language, add it here.
///
/// The project's own element types (a class, e.g. an AutoDerivative)
/// aren't listed here, so this file stays the same in every project.
/// They are in the project's fp_blitz_serialize_types.h, if it has one,
/// which defines FP_BLITZ_SERIALIZE_PROJECT_TYPES(X) the same way
/// (declaring the classes is enough there) and
/// FP_BLITZ_SERIALIZE_PROJECT_INCLUDE, the header that defines them, for
/// blitz_array_serialize_support.cc. A class element is written element
/// by element with its own serialize(), as std::string is.
//-----------------------------------------------------------------------

#define FP_BLITZ_SERIALIZE_TYPES(X)                                            \
  X(double, 5)                                                                 \
  X(float, 5)                                                                  \
  X(int, 5)                                                                    \
  X(unsigned int, 5)                                                           \
  X(short int, 5)                                                              \
  X(unsigned short int, 5)                                                     \
  X(bool, 5)                                                                   \
  X(char, 5)                                                                   \
  X(std::string, 2)

#if __has_include("fp_blitz_serialize_types.h")
#include "fp_blitz_serialize_types.h"
#endif
#ifndef FP_BLITZ_SERIALIZE_PROJECT_TYPES
#define FP_BLITZ_SERIALIZE_PROJECT_TYPES(X)
#endif

namespace FullPhysics::detail {
template<class T> inline constexpr int blitz_serialize_max_rank = 0;
#define FP_BLITZ_SERIALIZE_MAX_RANK(T, R)                                      \
  template<> inline constexpr int blitz_serialize_max_rank<T> = R;
FP_BLITZ_SERIALIZE_TYPES(FP_BLITZ_SERIALIZE_MAX_RANK)
FP_BLITZ_SERIALIZE_PROJECT_TYPES(FP_BLITZ_SERIALIZE_MAX_RANK)
#undef FP_BLITZ_SERIALIZE_MAX_RANK
}

namespace boost::serialization {
//-----------------------------------------------------------------------
/// Save and load a blitz::Array. The archive has the shape and the
/// values in row-major order: any storage order, stride or direction is
/// written that way, and a loaded array is always row-major with base 0.
/// The base isn't recorded, so saving an array with a nonzero base
/// throws (a Fortran-ordered array has base 1). Defined in
/// blitz_array_serialize_support.cc for the element types and ranks in
/// FP_BLITZ_SERIALIZE_TYPES and FP_BLITZ_SERIALIZE_PROJECT_TYPES.
///
/// A class with a column-major (Fortran order) member converts it in its
/// own load(): the loaded array is row-major.
//-----------------------------------------------------------------------

template<class Archive, class T, int N>
void save(Archive& ar, const blitz::Array<T, N>& A, const unsigned version);
template<class Archive, class T, int N>
void load(Archive& ar, blitz::Array<T, N>& A, const unsigned version);

// What BOOST_SERIALIZATION_SPLIT_FREE does, for every T and N at once
// (the macro can't take a type with a comma in it, which is why there
// used to be a typedef and a macro line for each type and rank).
template<class Archive, class T, int N>
void serialize(Archive& ar, blitz::Array<T, N>& A, const unsigned version)
{
  static_assert(N >= 1 && N <= FullPhysics::detail::blitz_serialize_max_rank<T>,
                "blitz::Array serialization: this element type and rank "
                "aren't in FP_BLITZ_SERIALIZE_TYPES "
                "(blitz_array_serialize_support.h) or "
                "FP_BLITZ_SERIALIZE_PROJECT_TYPES "
                "(fp_blitz_serialize_types.h)");
  split_free(ar, A, version);
}
}
