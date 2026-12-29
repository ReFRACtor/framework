#include "hdf_file_generating.h"
#include "expandvars.h"
#include "logger.h"

using namespace FullPhysics;

//-----------------------------------------------------------------------
/// Closes the file, or abandons it if the object is destroyed by an
/// exception: the file is then only half written. An error is only
/// logged, a destructor can't throw:
/// call close() to find out about one.
//-----------------------------------------------------------------------

HdfFileGenerating::~HdfFileGenerating()
{
  try {
    if(std::uncaught_exceptions() > nexception)
      abandon();
    else
      close();
  } catch(const std::exception& e) {
    Logger::error() << "Closing " << fname << ": " << e.what() << "\n";
  } catch(...) { // H5::Exception isn't a std::exception
    Logger::error() << "Trouble closing " << fname << "\n";
  }
}

//-----------------------------------------------------------------------
/// Close a file, changing the name to the final name. This is
/// automatically called by the destructor (unless an exception ends the
/// object's life), so you don't need to call this directly.
//-----------------------------------------------------------------------

void HdfFileGenerating::close()
{
  if(hdf_file_) {
    hdf_file_->close();
    hdf_file_.reset();
    // HdfFile expands the name it is given, so expand here too
    int status = rename(expandvars(fname + ".generating").c_str(),
                        expandvars(fname).c_str());
    if(status != 0)
      throw Exception("Trouble renaming the file " + fname + ".generating to " +
                      fname);
  }
}

HdfFile& HdfFileGenerating::hdf_file()
{
  if(!hdf_file_) {
    // Create with ".generating", which we remove when done creating
    // file. A file with the final name is replaced by the rename.
    hdf_file_.reset(new HdfFile(fname + ".generating", HdfFile::CREATE));
  }
  return *hdf_file_;
}

//-----------------------------------------------------------------------
/// Abandon a file and clean it up. This would normally be called if
/// an error condition occurs and we can't finish creating the file.
//-----------------------------------------------------------------------

void HdfFileGenerating::abandon()
{
  if(hdf_file_) {
    // Try to close first, but don't fail if closing fails.
    try {
      hdf_file_->close();
    } catch(...) {
    }
    hdf_file_.reset();
    // Don't bother checking return code, if removing fails we don't
    // have anything else to try.
    remove(expandvars(fname + ".generating").c_str());
  }
}

void HdfFileGenerating::print(std::ostream& Os) const
{
  Os << "HdfFileGenerating: \n"
     << "  File name: " << fname << "\n";
}
