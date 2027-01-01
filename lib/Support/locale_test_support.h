#pragma once
#include <locale>
#include <string>

namespace FullPhysics {
/****************************************************************/ /**
   While this object exists the C++ global locale writes and reads
   numbers as German does, "1.234,5" for 1234.5. Streams made in that
   time have this locale, until they are imbued with another one.

   This doesn't need a locale installed on the system.
*******************************************************************/

class DecimalCommaLocale {
public:
  DecimalCommaLocale()
    : old(std::locale::global(std::locale(std::locale(), new Punct)))
  {
  }
  ~DecimalCommaLocale() { std::locale::global(old); }
  DecimalCommaLocale(const DecimalCommaLocale&) = delete;
  DecimalCommaLocale& operator=(const DecimalCommaLocale&) = delete;

private:
  struct Punct : std::numpunct<char> {
    char do_decimal_point() const override { return ','; }
    char do_thousands_sep() const override { return '.'; }
    std::string do_grouping() const override { return "\3"; }
  };
  std::locale old;
};
}
