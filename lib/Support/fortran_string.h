#ifndef FORTRAN_STRING_H
#define FORTRAN_STRING_H
#include <string>
#include <blitz/array.h>

namespace FullPhysics {
/****************************************************************/ /**
  Text that Fortran wrote into a character array, as a string. It ends
  at the first null character, or at the end of the array if there is
  none.
*******************************************************************/

inline std::string fortran_string(const blitz::Array<char, 1>& A)
{
  const std::string s(A.begin(), A.end());
  return s.substr(0, s.find('\0'));
}
}
#endif
