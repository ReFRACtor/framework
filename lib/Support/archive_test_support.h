#pragma once
#include <cctype>
#include <string>

// For tests that compare a Boost serialization archive with one written
// earlier.

namespace FullPhysics {
/****************************************************************/ /**
   An XML or binary archive with Boost's own archive version number
   blanked out. Boost writes that number in the archive's header and
   raises it with some releases (20 up to Boost 1.92, 21 in 1.93) without
   any change in the classes. Only the header's number is changed: the
   class versions, and everything else, stay as they are. Data without
   the header is returned as it is.
*******************************************************************/

inline std::string without_archive_version(std::string Data)
{
  const std::string signature = "serialization::archive";
  const std::string xml_start = "signature=\"" + signature + "\" version=\"";
  std::string::size_type p = Data.find(xml_start);
  if(p != std::string::npos) {
    p += xml_start.size();
    std::string::size_type e = p;
    while(e < Data.size() && std::isdigit(static_cast<unsigned char>(Data[e])))
      ++e;
    return Data.replace(p, e - p, "*");
  }
  // Binary: the signature's length (8 bytes), the signature, and the
  // version as a 2 byte integer
  const std::string::size_type start = 8;
  if(Data.size() >= start + signature.size() + 2 &&
     Data.compare(start, signature.size(), signature) == 0)
    Data.replace(start + signature.size(), 2, "**");
  return Data;
}

/****************************************************************/ /**
   True if two archives have the same bytes, other than Boost's archive
   version number (see without_archive_version).
*******************************************************************/

inline bool same_archive(const std::string& A, const std::string& B)
{
  return without_archive_version(A) == without_archive_version(B);
}
}
