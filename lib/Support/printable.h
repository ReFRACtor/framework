#ifndef PRINTABLE_H
#define PRINTABLE_H
#include "generic_object.h"
#include "ostream_pad.h"
#include <sstream>

namespace FullPhysics {

/****************************************************************/ /**
  This is a Mixin for classes that can be printed. 
  
  There are two different functions we want to use for printing. For
  normal C++ use, we want the usual "<<" notation, e.g., cout << foo.
  For use with languages such as Python that don't have a native stream
  type, we want to "print_to_string()", which returns a string that
  Python can directly work with.

  We implement both of these functions in terms of a third function,
  "print(ostream& Os)".

  Classes T that want to be printable in both C++ and other languages
  should derive from Printable<T>, and then define print(ostream& Os). 
*******************************************************************/

template<class T> class Printable : public virtual GenericObject {
public:
  //-----------------------------------------------------------------------
  /// Print to string. This is primarily useful for SWIG wrappers to
  /// this class, e.g. __str__ in Python.
  //-----------------------------------------------------------------------

  std::string print_to_string() const
  {
    std::ostringstream os;
    static_cast<const T*>(this)->print_wrapper(os);
    return os.str();
  }

  // Alternative to print, this works better with python. If this
  // is an empty string we fall back to print - so C++ classes work
  // without change but python can intercept this by overriding desc.
  virtual std::string desc() const { return ""; }

  // Desc causes a infinite loop if we try to print the base class in
  // python. So give a member function to do this directly
  std::string print_parent() const
  {
    std::ostringstream os;
    {
      // The pad writes to os only when it is flushed or destroyed,
      // so it must be gone before os.str() is taken.
      OstreamPad opad(os, "    ");
      static_cast<const T*>(this)->print(opad);
    }
    return os.str();
  }
  void print_wrapper(std::ostream& Os) const
  {
    std::string d = desc();
    if(!d.empty())
      Os << d;
    else
      static_cast<const T*>(this)->print(Os);
  }

  //-----------------------------------------------------------------------
  /// Print to stream.
  //-----------------------------------------------------------------------

  friend std::ostream& operator<<(std::ostream& Os, const T& P)
  {
    P.print_wrapper(Os);
    return Os;
  }
};
}
#endif
