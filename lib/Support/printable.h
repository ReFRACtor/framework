#ifndef PRINTABLE_H
#define PRINTABLE_H
#include "generic_object.h"
#include "ostream_pad.h"
#include <format>
#include <sstream>
#include <string>
#include <string_view>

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
  should derive from Printable<T>, and then define print(ostream& Os):
  "virtual void print(std::ostream& Os) const" in the first class that
  has it, and with "override" in classes derived from that one.

  std::format("{}", foo) gives the same text as "<<" (see the
  std::formatter at the end of this file).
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
private:
  // Only T can derive from Printable<T> (so class A : Printable<B> is an
  // error, not a class that prints as a B).
  Printable() = default;
  friend T;
};

//-----------------------------------------------------------------------
/// Anything that can be printed with "<<" through Printable: a class
/// derived from Printable<T>, or from a class that is, which has
/// print(std::ostream&).
//-----------------------------------------------------------------------

template<class T>
concept PrintableObject = requires(const T& V, std::ostream& Os) {
  V.print_wrapper(Os);
  V.print(Os);
};
}

//-----------------------------------------------------------------------
/// std::format support for Printable classes, the same text as "<<".
/// This reuses the std::string_view formatter, so width, fill and
/// alignment work (e.g. "{:>20}").
//-----------------------------------------------------------------------

// A specialization of std::formatter for a program-defined type, which the
// standard allows.
template<FullPhysics::PrintableObject T>
// NOLINTNEXTLINE(bugprone-std-namespace-modification)
struct std::formatter<T, char> : std::formatter<std::string_view, char> {
  auto format(const T& V, std::format_context& Ctx) const
  {
    return std::formatter<std::string_view, char>::format(V.print_to_string(),
                                                          Ctx);
  }
};
#endif
