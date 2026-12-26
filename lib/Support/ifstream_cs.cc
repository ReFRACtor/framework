#include "ifstream_cs.h"
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filter/line.hpp>

using namespace FullPhysics;

namespace {
// Removes each line's text from the first Comment_start to its end.
class CommentFilter : public boost::iostreams::line_filter {
public:
  explicit CommentFilter(const std::string& Comment_start)
    : comment_start(Comment_start)
  {
  }
private:
  std::string do_filter(const std::string& Line) override
  {
    return Line.substr(0, Line.find(comment_start));
  }
  std::string comment_start;
};
}

//-----------------------------------------------------------------------
/// Open file to read, decompressing if necessary and filtering
/// comments. Comment_start is plain text (not a regular expression):
/// from its first occurrence on a line to the end of that line is
/// skipped.
//-----------------------------------------------------------------------

IfstreamCs::IfstreamCs(const std::string& Fname,
                       const std::string& Comment_start)
  : FilteringIstream(Fname)
{
  sb.push(CommentFilter(Comment_start));
  if(Fname.ends_with(".gz"))
    sb.push(boost::iostreams::gzip_decompressor());
  sb.push(f);
}
