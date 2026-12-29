#include <iostream>
#include "serialize_function.h"
#include "serialize_shared_ptr.h"
#include "weak_ptr_serialize_support.h"
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <stdexcept>
#include <fstream>
#include <locale>
#include <memory>
#include <system_error>
#include <sstream>
#include <filesystem>
#include <string>
#include <unistd.h>
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#ifdef SWIG_HAVE_BOOST_SERIALIZATION
#include <boost/archive/xml_archive_exception.hpp>
#include <boost/archive/polymorphic_xml_iarchive.hpp>
#include <boost/archive/polymorphic_xml_oarchive.hpp>
#include <boost/archive/polymorphic_binary_iarchive.hpp>
#include <boost/archive/polymorphic_binary_oarchive.hpp>
#endif
using namespace SWIG_MAPPER_NAMESPACE;

/****************************************************************/ /**
   This allows filtering stream to be created on top of an
   underlying ofstream. See boost::iostream documentation for details
   on how to create these. This class is intended to be used as a base
   class for other classes that assemble the proper filters.
*******************************************************************/

class FilteringOstream : public std::ostream {
public:
  ~FilteringOstream() override = default;
protected:
  //-----------------------------------------------------------------------
  /// Constructor. This sets up the stream buffer, but nothing is placed
  /// in the filter. The derived class opens the file and sets up the
  /// streambuf.
  //-----------------------------------------------------------------------

  FilteringOstream() : std::ostream(&sb)
  {
    // The numbers in an archive don't depend on the program's locale
    imbue(std::locale::classic());
  }

  //-----------------------------------------------------------------------
  /// Underlying ofstream.
  //-----------------------------------------------------------------------

  std::ofstream f;

  //-----------------------------------------------------------------------
  /// Filtering streambuf.
  //-----------------------------------------------------------------------

  boost::iostreams::filtering_ostreambuf sb;
};

/****************************************************************/ /**
   This allows filtering stream to created on top of an
   underlying ifstream. See boost::iostream documentation for details
   on how to create these. This class is intended to be used as a base
   class for other classes that assemble the proper filters.
*******************************************************************/

class FilteringIstream : public std::istream {
public:
  ~FilteringIstream() override = default;
  /// True if the file was opened. The stream's own state doesn't say: it
  /// is that of the filtering buffer.
  bool is_open() const { return f.is_open(); }
protected:
  //-----------------------------------------------------------------------
  /// Constructor. This opens the given file and sets up the stream
  /// buffer, but nothing is placed in the filter. The derived class should
  /// set up the streambuf.
  //-----------------------------------------------------------------------

  FilteringIstream(const std::string& Fname)
    : std::istream(&sb), f(Fname.c_str())
  {
    imbue(std::locale::classic());
  }

  //-----------------------------------------------------------------------
  /// Underlying ifstream.
  //-----------------------------------------------------------------------

  std::ifstream f;

  //-----------------------------------------------------------------------
  /// Filtering streambuf.
  //-----------------------------------------------------------------------

  boost::iostreams::filtering_istreambuf sb;
};

//-----------------------------------------------------------------------
/// The end of OstreamCompress's filter chain: passes the data to the
/// file's buffer, and throws on a short write. A std::ofstream at the
/// end of the chain reports a short write only by the count it returns,
/// and the gzip filter retries such a write forever (a full disk hung
/// the program). Boost.Iostreams swallows a sink's exceptions while
/// flushing and closing the chain, so the sink also records the error
/// (shared, because the chain copies the sink), which
/// OstreamCompress::close checks.
//-----------------------------------------------------------------------

class CheckedSink {
public:
  typedef char char_type;
  typedef boost::iostreams::sink_tag category;
  CheckedSink(std::ofstream& F, const std::shared_ptr<std::string>& Err)
    : f(&F), err(Err)
  {
  }
  std::streamsize write(const char* S, std::streamsize N)
  {
    if(err->empty()) {
      errno = 0;
      if(f->rdbuf()->sputn(S, N) == N)
        return N;
      *err = (errno != 0 ? std::generic_category().message(errno)
                         : std::string("write failed"));
    }
    throw std::runtime_error(*err);
  }
private:
  std::ofstream* f;
  std::shared_ptr<std::string> err;
};

/****************************************************************/ /**
/// This opens a file for writing, possibly with automatic
/// compression. We look at the File name, and if ends if ".gz" then
/// we automatically gzip the file.
///
/// Call close() after the archive is destroyed (its destructor writes
/// the closing tag): it writes the rest of the data, and throws if any
/// write failed. The destructor only cleans up after an error. The
/// stream has no exception mask on purpose: a failed write in the
/// archive's destructor would then call std::terminate. A write error
/// sets badbit instead, and the recorded error or close() reports it.
*******************************************************************/

class OstreamCompress : public FilteringOstream {
public:
  //-----------------------------------------------------------------------
  /// This opens a file for writing, possibly with automatic
  /// compression. We look at the File name, and if ends if ".gz" then
  /// we automatically gzip the file. Throws if the file can't be
  /// opened, naming the file and the reason.
  //-----------------------------------------------------------------------
  OstreamCompress(const std::string& Fname)
    : fname(Fname), err(std::make_shared<std::string>())
  {
    errno = 0;
    f.open(Fname.c_str());
    if(!f)
      throw std::runtime_error("Trouble opening file " + Fname +
                               " for writing" + errno_text());
    if(Fname.ends_with(".gz"))
      sb.push(boost::iostreams::gzip_compressor());
    sb.push(CheckedSink(f, err));
  }
  ~OstreamCompress() override = default;

  //-----------------------------------------------------------------------
  /// Write the rest of the data and close the file. Throws if any write
  /// failed.
  //-----------------------------------------------------------------------
  void close()
  {
    flush();
    try {
      sb.reset(); // Closes the filter chain: writes the gzip trailer
    } catch(...) {
      throw_if_error();
      throw;
    }
    errno = 0;
    f.close();
    throw_if_error();
    if(f.fail() || bad())
      throw std::runtime_error("Trouble writing file " + fname + errno_text());
  }

  //-----------------------------------------------------------------------
  /// If a write failed, throw an exception naming the file and the
  /// reason.
  //-----------------------------------------------------------------------
  void throw_if_error() const
  {
    if(!err->empty())
      throw std::runtime_error("Trouble writing file " + fname + ": " + *err);
  }
private:
  static std::string errno_text()
  {
    if(errno == 0)
      return "";
    return ": " + std::generic_category().message(errno);
  }
  std::string fname;
  std::shared_ptr<std::string> err;
};

/****************************************************************/ /**
/// This opens a file for reading, possibly with automatic
/// decompression. We look at the File name, and if ends if ".gz" then
/// we automatically gunzip the file.
///
/// See all also IfstreamCs which both handles decompression and
/// stripping out comments.
*******************************************************************/

class IstreamCompress : public FilteringIstream {
public:
  //-----------------------------------------------------------------------
  /// This opens a file for reading, possibly with automatic
  /// decompression. We look at the File name, and if ends if ".gz" then
  /// we automatically gunzip the file.
  ///
  /// See all also IfstreamCs which both handles decompression and
  /// stripping out comments.
  //-----------------------------------------------------------------------
  IstreamCompress(const std::string& Fname) : FilteringIstream(Fname)
  {
    if(Fname.ends_with(".gz"))
      sb.push(boost::iostreams::gzip_decompressor());
    sb.push(f);
  }
  ~IstreamCompress() override = default;
};

//-----------------------------------------------------------------------
/// Utility class. This changes to a new directory, and on destruction
/// changes back.
//-----------------------------------------------------------------------

class DirChange {
public:
  DirChange(const std::string& newdir)
  {
    dirhandle = open(".", O_RDONLY);
    if(dirhandle == -1)
      throw std::runtime_error("Open failed");
    int status = chdir(newdir.c_str());
    if(status != 0) {
      close(dirhandle);
      throw std::runtime_error("Could not change to directory");
    }
  }
  ~DirChange()
  {
    int status = fchdir(dirhandle);
    if(status != 0) {
      // Don't throw, because this terminates. Note we still need to
      // close dirhandle below, so just fall through rather than
      // closing here too -- closing the same fd number twice risks
      // closing an unrelated fd that another thread has since reused.
      //      throw std::runtime_error("Call to fchdir failed");
    }
    close(dirhandle);
  }
private:
  int dirhandle;
};

//-----------------------------------------------------------------------
/// Return true if we were built with serialization support, false
/// otherwise.
//-----------------------------------------------------------------------

bool SWIG_MAPPER_NAMESPACE::have_serialize_supported()
{
#ifdef SWIG_HAVE_BOOST_SERIALIZATION
  return true;
#else
  return false;
#endif
}

static bool skip_weak_ptr_handling_val = false;

//-----------------------------------------------------------------------
/// As described in weak_ptr_serialize_support, we can optionally
/// handle boost::weak_ptr for transversing the serialization twice -
/// once to mark pointer we encounter and once to serialize all
/// weak_ptr pointing to objects we encountered.
///
/// If you don't actually need this support for boost::weak_ptr, you
/// can turn this off and avoid the cost of navigating twice through
/// the serialization.
//-----------------------------------------------------------------------

bool SWIG_MAPPER_NAMESPACE::skip_weak_ptr_handling()
{
  return skip_weak_ptr_handling_val;
}

//-----------------------------------------------------------------------
/// As described in weak_ptr_serialize_support, we can optionally
/// handle boost::weak_ptr for transversing the serialization twice -
/// once to mark pointer we encounter and once to serialize all
/// weak_ptr pointing to objects we encountered.
///
/// If you don't actually need this support for boost::weak_ptr, you
/// can turn this off and avoid the cost of navigating twice through
/// the serialization.
//-----------------------------------------------------------------------

void SWIG_MAPPER_NAMESPACE::skip_weak_ptr_handling(bool Skip)
{
  skip_weak_ptr_handling_val = Skip;
}

//-----------------------------------------------------------------------
/// Function to go through serialization, marking all pointers we
/// encounter.
//-----------------------------------------------------------------------

[[maybe_unused]] static void
mark_pointer([[maybe_unused]] const boost::shared_ptr<GenericObject>& Obj)
{
#ifdef SWIG_HAVE_BOOST_SERIALIZATION
  // The scope's marks start empty, so skipping the first pass means no
  // weak_ptr to a GenericObject is kept.
  if(skip_weak_ptr_handling())
    return;
  std::ostringstream os_first_pass;
  boost::archive::polymorphic_binary_oarchive oa(os_first_pass);
  oa << boost::serialization::make_nvp("geocal_object", Obj);
  // Don't actually want output, just side effect of marking pointers
#else
  throw std::runtime_error(
      "SWIG_MAPPER_NAMESPACE was not built with boost::serialization support");
#endif
}

#ifdef SWIG_HAVE_BOOST_SERIALIZATION
//-----------------------------------------------------------------------
/// Write Obj to a file with the archive OArchive. If the archive throws
/// because a write failed (boost reports "output stream error"), throw
/// the recorded error instead, which names the file and the reason.
//-----------------------------------------------------------------------

template<class OArchive>
static void write_file(const std::string& Fname,
                       const boost::shared_ptr<GenericObject>& Obj)
{
  OstreamCompress os(Fname);
  try {
    OArchive oa(os);
    oa << boost::serialization::make_nvp("geocal_object", Obj);
  } catch(...) {
    os.throw_if_error();
    throw;
  }
  os.close();
}
#endif

#ifdef SWIG_HAVE_BOOST_SERIALIZATION
//-----------------------------------------------------------------------
/// Read an object from the file Fname with the archive IArchive.
/// Relative names in the archive are relative to its directory, so we
/// change to that directory while reading.
///
/// A file that isn't an archive of this kind, or is damaged or cut
/// short, makes boost (or the gzip filter) throw an error that doesn't
/// name the file: "input stream error" with the text of whatever errno
/// was left by earlier, unrelated calls (a corrupt xml file came out as
/// "No such file or directory"), or std::bad_alloc for a binary archive
/// that asks for an absurd length. Throw one that names the file
/// instead. An exception from the code of the class being loaded is
/// passed on as it is.
//-----------------------------------------------------------------------

template<class IArchive>
static boost::shared_ptr<GenericObject> read_file(const std::string& Fname)
{
  errno = 0;
  IstreamCompress is(Fname.c_str());
  if(!is.is_open())
    throw std::runtime_error("Trouble opening file " + Fname + " for reading" +
                             (errno != 0 ? ": " +
                              std::generic_category().message(errno) :
                              std::string()));
  auto fail = [&](const std::string& Why) {
    return std::runtime_error("Trouble reading file " + Fname + ": " + Why +
                              " (the file isn't an archive of the kind its "
                              "name says, or it is damaged or incomplete)");
  };
  std::filesystem::path p(Fname);
  std::string dir = p.parent_path().string();
  if(dir == "")
    dir = ".";
  boost::shared_ptr<GenericObject> obj;
  try {
    errno = 0;
    IArchive ia(is);
    DirChange d(dir);
    ia >> boost::serialization::make_nvp("geocal_object", obj);
  } catch(const boost::archive::archive_exception& e) {
    if(e.code == boost::archive::archive_exception::input_stream_error)
      throw fail(std::string("input stream error") +
                 (errno != 0 ? ": " + std::generic_category().message(errno) :
                  std::string()));
    // Boost 1.93 reports text that isn't XML with an exception of its own,
    // earlier versions as an input stream error
    if(e.code == boost::archive::archive_exception::invalid_signature ||
       dynamic_cast<const boost::archive::xml_archive_exception*>(&e))
      throw fail(e.what());
    // E.g. "unregistered class": the file is an archive, of something
    // this program can't make
    throw std::runtime_error("Trouble reading file " + Fname + ": " +
                             e.what());
  } catch(const std::ios_base::failure& e) {
    throw fail(e.what());
  } catch(const std::bad_alloc&) {
    throw fail("out of memory");
  } catch(const std::length_error&) {
    // A binary archive that asks for a longer string than there can be
    throw fail("a length that isn't possible");
  }
  return obj;
}
#endif

//-----------------------------------------------------------------------
/// Simple function that wraps around writing a boost::serialization
/// to a xml archive. We abstract this
/// away to give a slightly cleaner interface, but mostly so we can
/// later have the option of changing the underlying serialization. This
/// is a more limited interface, we can only write or read a single
/// object. But this is what we primarily do anyways, and we can easily
/// create higher level container objects if we end up needing multiple
/// objects (e.g., can have a std::map if we end up needing it).
//-----------------------------------------------------------------------

void SWIG_MAPPER_NAMESPACE::serialize_write(
    [[maybe_unused]] const std::string& Fname,
    [[maybe_unused]] const boost::shared_ptr<GenericObject>& Obj)
{
#ifdef SWIG_HAVE_BOOST_SERIALIZATION
  // Marks of our own for the mark pass and the write, so a write nested
  // in this one doesn't disturb them (weak_ptr_serialize_support.h).
  PtrSerializeScope scope;
  mark_pointer(Obj);
  write_file<boost::archive::polymorphic_xml_oarchive>(Fname, Obj);
#else
  throw std::runtime_error(
      "SWIG_MAPPER_NAMESPACE was not built with boost::serialization support");
#endif
}

void SWIG_MAPPER_NAMESPACE::serialize_write_binary(
    [[maybe_unused]] const std::string& Fname,
    [[maybe_unused]] const boost::shared_ptr<GenericObject>& Obj)
{
#ifdef SWIG_HAVE_BOOST_SERIALIZATION
  // Marks of our own for the mark pass and the write, so a write nested
  // in this one doesn't disturb them (weak_ptr_serialize_support.h).
  PtrSerializeScope scope;
  mark_pointer(Obj);
  write_file<boost::archive::polymorphic_binary_oarchive>(Fname, Obj);
#else
  throw std::runtime_error(
      "SWIG_MAPPER_NAMESPACE was not built with boost::serialization support");
#endif
}

//-----------------------------------------------------------------------
/// Variation of serialize_write that writes to a string instead of a file.
//-----------------------------------------------------------------------

std::string SWIG_MAPPER_NAMESPACE::serialize_write_string(
    [[maybe_unused]] const boost::shared_ptr<GenericObject>& Obj)
{
#ifdef SWIG_HAVE_BOOST_SERIALIZATION
  // Marks of our own for the mark pass and the write, so a write nested
  // in this one doesn't disturb them (weak_ptr_serialize_support.h).
  PtrSerializeScope scope;
  mark_pointer(Obj);
  std::ostringstream os;
  // The numbers in an archive don't depend on the program's locale
  os.imbue(std::locale::classic());
  {
    boost::archive::polymorphic_xml_oarchive oa(os);
    oa << boost::serialization::make_nvp("geocal_object", Obj);
  }
  return os.str();
#else
  throw std::runtime_error(
      "SWIG_MAPPER_NAMESPACE was not built with boost::serialization support");
#endif
}

//-----------------------------------------------------------------------
/// Variation of serialize_write that writes to a binary string
/// instead of xml
//-----------------------------------------------------------------------

std::string SWIG_MAPPER_NAMESPACE::serialize_write_binary(
    [[maybe_unused]] const boost::shared_ptr<GenericObject>& Obj)
{
#ifdef SWIG_HAVE_BOOST_SERIALIZATION
  // Marks of our own for the mark pass and the write, so a write nested
  // in this one doesn't disturb them (weak_ptr_serialize_support.h).
  PtrSerializeScope scope;
  mark_pointer(Obj);
  std::ostringstream os;
  {
    boost::archive::polymorphic_binary_oarchive oa(os);
    oa << boost::serialization::make_nvp("geocal_object", Obj);
  }
  return os.str();
#else
  throw std::runtime_error(
      "SWIG_MAPPER_NAMESPACE was not built with boost::serialization support");
#endif
}

//-----------------------------------------------------------------------
/// Variation of serialize_read_generic that takes a binary string rather
/// than xml
//-----------------------------------------------------------------------

boost::shared_ptr<GenericObject> SWIG_MAPPER_NAMESPACE::serialize_read_binary(
    [[maybe_unused]] const std::string& Data)
{
#ifdef SWIG_HAVE_BOOST_SERIALIZATION
  std::istringstream is(Data);
  boost::archive::polymorphic_binary_iarchive ia(is);
  boost::shared_ptr<GenericObject> obj;
  ia >> boost::serialization::make_nvp("geocal_object", obj);
  return obj;
#else
  throw std::runtime_error(
      "SWIG_MAPPER_NAMESPACE was not built with boost::serialization support");
#endif
}

//-----------------------------------------------------------------------
/// Simple function that wraps around reading a boost::serialization
/// to a xml archive. We abstract this
/// away to give a slightly cleaner interface, but mostly so we can
/// later have the option of changing the underlying serialization. This
/// is a more limited interface, we can only write or read a single
/// object. But this is what we primarily do anyways, and we can easily
/// create higher level container objects if we end up needing multiple
/// objects (e.g., can have a std::map if we end up needing it).
///
/// Note that it can often be useful to have relative pathnames in a
/// xml file (e.g., we have a test xml file that is delivered with the
/// source, where the absolute path might changes). So before doing
/// the object creation, we change to the local directory of the xml
/// file. These means paths are relative to the xml file, *not* our
/// current directory.
//-----------------------------------------------------------------------

boost::shared_ptr<GenericObject> SWIG_MAPPER_NAMESPACE::serialize_read_generic(
    [[maybe_unused]] const std::string& Fname)
{
#ifdef SWIG_HAVE_BOOST_SERIALIZATION
  return read_file<boost::archive::polymorphic_xml_iarchive>(Fname);
#else
  throw std::runtime_error(
      "SWIG_MAPPER_NAMESPACE was not built with boost::serialization support");
#endif
}

boost::shared_ptr<GenericObject>
SWIG_MAPPER_NAMESPACE::serialize_read_binary_generic(
    [[maybe_unused]] const std::string& Fname)
{
#ifdef SWIG_HAVE_BOOST_SERIALIZATION
  return read_file<boost::archive::polymorphic_binary_iarchive>(Fname);
#else
  throw std::runtime_error(
      "SWIG_MAPPER_NAMESPACE was not built with boost::serialization support");
#endif
}

//-----------------------------------------------------------------------
/// Variation of serialize_read_generic that takes a string rather
/// than reading a file.
//-----------------------------------------------------------------------

boost::shared_ptr<GenericObject>
SWIG_MAPPER_NAMESPACE::serialize_read_generic_string(
    [[maybe_unused]] const std::string& Data)
{
#ifdef SWIG_HAVE_BOOST_SERIALIZATION
  std::istringstream is(Data);
  is.imbue(std::locale::classic());
  boost::archive::polymorphic_xml_iarchive ia(is);
  boost::shared_ptr<GenericObject> obj;
  ia >> boost::serialization::make_nvp("geocal_object", obj);
  return obj;
#else
  throw std::runtime_error(
      "SWIG_MAPPER_NAMESPACE was not built with boost::serialization support");
#endif
}
