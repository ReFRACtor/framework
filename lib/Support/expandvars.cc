#include "expandvars.h"
#include "fp_exception.h"
#include <cstdlib>

using namespace FullPhysics;

namespace {

// Not isalnum, which depends on the locale
bool is_name_char(char c, bool First)
{
  return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_' ||
         (!First && c >= '0' && c <= '9');
}

std::string value_of(const std::string& Name, const std::string& Fin)
{
  const char* v = std::getenv(Name.c_str());
  if(!v) {
    Exception e;
    e << "expandvars failed for string '" << Fin
      << "': the environment variable '" << Name << "' is not set";
    throw e;
  }
  return v;
}

} // namespace

//-----------------------------------------------------------------------
/// Expand the environment variables $NAME and ${NAME} in a file name,
/// and a leading ~ (alone or before a /) to the value of HOME.
///
/// Everything else is taken as it is, so a name can have blanks,
/// parentheses and the other characters that mean something to a
/// shell. This includes a $ that isn't followed by a name, and what a
/// variable contains, which isn't expanded again.
///
/// A variable that isn't set is an error. The name without it would be
/// that of another file.
//-----------------------------------------------------------------------

std::string FullPhysics::expandvars(const std::string& Fin)
{
  std::string res;
  std::size_t i = 0;
  if(Fin == "~" || Fin.starts_with("~/")) {
    res = value_of("HOME", Fin);
    i = 1;
  }
  while(i < Fin.size()) {
    if(Fin[i] == '$') {
      const bool brace = i + 1 < Fin.size() && Fin[i + 1] == '{';
      const std::size_t start = i + (brace ? 2 : 1);
      std::size_t end = start;
      while(end < Fin.size() && is_name_char(Fin[end], end == start))
        ++end;
      if(end > start && (!brace || (end < Fin.size() && Fin[end] == '}'))) {
        res += value_of(Fin.substr(start, end - start), Fin);
        i = end + (brace ? 1 : 0);
        continue;
      }
    }
    res += Fin[i++];
  }
  return res;
}
