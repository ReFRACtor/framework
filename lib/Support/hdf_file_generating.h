#pragma once
#include "hdf_file.h"
#include <boost/shared_ptr.hpp>
#include <exception>

namespace FullPhysics {
/****************************************************************/ /**
  To avoid creating files when an error occurs, we create the file
  with the name ".generating" appended. Only after the file has been
  fully written do we rename it without the ".generating" extension
  added. A file of the final name that was there before stays until
  then.

  The destructor closes the file (which renames it), or abandons it if
  an exception is what ends the object's life.

  This class handles this bit of logic.
*******************************************************************/

class HdfFileGenerating : public Printable<HdfFileGenerating> {
public:
  //-----------------------------------------------------------------------
  /// Create a HDF file with the given name. This should *not* have the
  /// ".generating" added, we add this in this class.
  //-----------------------------------------------------------------------

  explicit HdfFileGenerating(const std::string& Fname)
    : fname(Fname), nexception(std::uncaught_exceptions())
  {
  }
  ~HdfFileGenerating() override;
  HdfFileGenerating(const HdfFileGenerating&) = delete;
  HdfFileGenerating& operator=(const HdfFileGenerating&) = delete;
  void close();
  HdfFile& hdf_file();
  void abandon();
  void print(std::ostream& Os) const;
private:
  std::string fname;
  // Exceptions in flight at construction, more than that in the
  // destructor means that the stack is unwound past this object
  int nexception;
  boost::shared_ptr<HdfFile> hdf_file_;
};
}
