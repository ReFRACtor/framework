#pragma once
#include "fp_exception.h"
#include <blitz/array.h>

namespace FullPhysics {
//-----------------------------------------------------------------------
/// The setters of the RT interface classes copy into an array the
/// Fortran code (or the class) already has, so what they are given must
/// have its shape: Blitz checks that only in a Debug build, by ending
/// the process, and another build reads past the end of the smaller
/// one.
//-----------------------------------------------------------------------

template<class T1, class T2, int D>
void check_fortran_array_shape(const char* Name,
                               const blitz::Array<T1, D>& Fortran_array,
                               const blitz::Array<T2, D>& Value)
{
  if(blitz::all(Fortran_array.shape() == Value.shape()))
    return;
  Exception e;
  e << Name << ": the array given has the shape " << Value.shape()
    << ", it must be " << Fortran_array.shape();
  throw e;
}

//-----------------------------------------------------------------------
/// The logical arrays of one dimension may be given shorter than the
/// Fortran ones, only their elements are set then.
//-----------------------------------------------------------------------

template<class T1, class T2>
void check_fortran_array_fits(const char* Name,
                              const blitz::Array<T1, 1>& Fortran_array,
                              const blitz::Array<T2, 1>& Value)
{
  if(Value.rows() <= Fortran_array.rows())
    return;
  Exception e;
  e << Name << ": the array given has " << Value.rows()
    << " elements, there is room for " << Fortran_array.rows();
  throw e;
}
}
