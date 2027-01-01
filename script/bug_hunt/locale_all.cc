// Preloaded by the decimal comma runs: puts the process in the locale of the
// environment, as a program using the library might. setlocale doesn't change
// what new C++ streams use, so that is done only with BH_CXX_LOCALE set.
#include <clocale>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <locale>

namespace {
struct Init {
  Init()
  {
    try {
      if(std::getenv("BH_CXX_LOCALE"))
        std::locale::global(std::locale(""));
    } catch(const std::exception&) {
      std::fputs("locale_all: the locale isn't there\n", stderr);
      std::abort();
    }
    if(!std::setlocale(LC_ALL, ""))
      std::abort();
  }
} init;
}
