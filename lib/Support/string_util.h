#pragma once
#include <cstddef>
#include <string>

namespace FullPhysics {
//-----------------------------------------------------------------------
/// The text with the letters a to z as capitals, whatever the locale is.
//-----------------------------------------------------------------------

inline std::string to_upper(std::string S)
{
  for(char& c : S)
    if(c >= 'a' && c <= 'z')
      c = static_cast<char>(c - 'a' + 'A');
  return S;
}

//-----------------------------------------------------------------------
/// The text without the white space at its start and end.
//-----------------------------------------------------------------------

inline std::string trim(const std::string& S)
{
  const char* white = " \t\n\v\f\r";
  const std::size_t first = S.find_first_not_of(white);
  if(first == std::string::npos)
    return "";
  return S.substr(first, S.find_last_not_of(white) - first + 1);
}

//-----------------------------------------------------------------------
/// The text with each From replaced by To. An empty From changes
/// nothing.
//-----------------------------------------------------------------------

inline std::string replace_all(std::string S, const std::string& From,
                               const std::string& To)
{
  if(From.empty())
    return S;
  for(std::size_t p = S.find(From); p != std::string::npos;
      p = S.find(From, p + To.size()))
    S.replace(p, From.size(), To);
  return S;
}
}
