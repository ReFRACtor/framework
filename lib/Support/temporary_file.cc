#include "temporary_file.h"
#include "fp_exception.h"
#include <cerrno>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <system_error>
#include <unistd.h>

using namespace FullPhysics;

TemporaryFile::TemporaryFile()
{
  file_name_ =
      (std::filesystem::temp_directory_path() / "refractor-XXXXXX").string();
  // Creates the file, so another process can't get the same name
  const int fd = mkstemp(file_name_.data());
  if(fd == -1) {
    const std::error_code err(errno, std::generic_category());
    Exception e;
    e << "Can't create the temporary file " << file_name_ << ": "
      << err.message();
    throw e;
  }
  close(fd);
}

TemporaryFile::~TemporaryFile()
{
  std::error_code ignored;
  std::filesystem::remove(file_name_, ignored);
}

std::string TemporaryFile::content() const
{
  std::string res(std::filesystem::file_size(file_name_), '\0');
  std::ifstream in(file_name_, std::ios::binary);
  in.read(res.data(), static_cast<std::streamsize>(res.size()));
  if(!in) {
    Exception e;
    e << "Can't read the temporary file " << file_name_;
    throw e;
  }
  return res;
}
