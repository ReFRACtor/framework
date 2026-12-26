#ifndef FORTRAN_RECORD_IMAGE_H
#define FORTRAN_RECORD_IMAGE_H
#include "fp_exception.h"
#include <boost/filesystem.hpp>
#include <cstddef>
#include <string>

namespace FullPhysics {
//-----------------------------------------------------------------------
/// The LIDORT and VLIDORT interface classes are serialized as the bytes
/// of a Fortran unformatted file (the *_interface_masters_serialization.cc
/// files). Its records are sized by the maxima the RT code was built
/// with (the *_pars dimensions, e.g. VLIDORT_MAX_USER_VZANGLES), so an
/// archive written by a build with other maxima can't be read: the
/// Fortran read runs past the end of a record, and gfortran ends the
/// process for that. This compares the size of the archived image with
/// the size this build writes for the same object and throws first.
///
/// Obj is the object being loaded (default constructed, so its arrays
/// have this build's sizes), Data the image read from the archive. When
/// it throws, Boost.Serialization frees the object without running its
/// destructor, so what its constructor allocated leaks (a few MB, once
/// per failed load): Boost's load error path, accepted.
//-----------------------------------------------------------------------

template<class T>
void check_fortran_record_image(const T& Obj, const std::string& Data,
                                const std::string& Class_name,
                                const std::string& Rt_name)
{
  boost::filesystem::path f = boost::filesystem::temp_directory_path() /
                              boost::filesystem::unique_path();
  Obj.write_fortran_file(f.string());
  std::size_t sz = boost::filesystem::file_size(f);
  boost::filesystem::remove(f);
  if(sz != Data.size()) {
    Exception e;
    e << Class_name << ": the archive's Fortran record image has "
      << Data.size() << " bytes where this build writes " << sz
      << ": it was written by a build with other " << Rt_name
      << " dimensions (the maxima in " << Rt_name << "'s pars module) and "
      << "can't be read by this one";
    throw e;
  }
}
}
#endif
