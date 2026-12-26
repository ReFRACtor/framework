#ifndef ARRAY_LAYOUT_TEST_SUPPORT_H
#define ARRAY_LAYOUT_TEST_SUPPORT_H
#include <blitz/array.h>
#include <vector>

namespace FullPhysics {
//-----------------------------------------------------------------------
/// The same matrix stored in the ways a caller can have it: in C order, in
/// Fortran order, as every second column of a larger array, and with the
/// rows reversed. Code that takes an array has to give the same answer for
/// each.
//-----------------------------------------------------------------------

template<class T>
std::vector<blitz::Array<T, 2>> array_layouts(const blitz::Array<T, 2>& M)
{
  using blitz::Array;
  using blitz::Range;
  Array<T, 2> c(M.shape());
  c = M;
  Array<T, 2> fortran(M.shape(), blitz::ColumnMajorArray<2>());
  fortran = M;
  Array<T, 2> wide(M.rows(), 2 * M.cols());
  wide = T();
  Array<T, 2> sliced(wide(Range::all(), Range(0, blitz::toEnd, 2)));
  sliced = M;
  Array<T, 2> backwards(M.shape());
  Array<T, 2> reversed(backwards.reverse(blitz::firstDim));
  reversed = M;
  return {c, fortran, sliced, reversed};
}
}
#endif
