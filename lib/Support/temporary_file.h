#pragma once
#include <string>

namespace FullPhysics {
/****************************************************************/ /**
  An empty file with a name no other file has, removed again by the
  destructor. It is in the directory for temporary files (TMPDIR, or
  /tmp), not in the current one, which may not be writable.
*******************************************************************/
class TemporaryFile {
public:
  TemporaryFile();
  ~TemporaryFile();
  TemporaryFile(const TemporaryFile&) = delete;
  TemporaryFile& operator=(const TemporaryFile&) = delete;
  const std::string& file_name() const { return file_name_; }

  //-----------------------------------------------------------------------
  /// Everything the file has now.
  //-----------------------------------------------------------------------

  std::string content() const;
private:
  std::string file_name_;
};
}
