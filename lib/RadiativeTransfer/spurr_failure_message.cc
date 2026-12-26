#include "spurr_failure_message.h"
#include <vector>

using namespace FullPhysics;

namespace {
// The Fortran strings are padded with blanks
std::string trimmed(const std::string& s)
{
  const char* blank = " \t";
  std::size_t first = s.find_first_not_of(blank);
  if(first == std::string::npos)
    return "";
  return s.substr(first, s.find_last_not_of(blank) - first + 1);
}

void add_line(std::string& res, const std::string& indent, const std::string& s)
{
  std::string t = trimmed(s);
  if(!t.empty())
    res += indent + t + "\n";
}

// Message 0 is the one for success ("Successful Check of ..."), which
// the Fortran sets before it looks for errors
void add_messages(std::string& res, int number,
                  const std::vector<std::string>& messages,
                  const std::vector<std::string>& actions = {})
{
  for(std::size_t i = 1; i < messages.size() && static_cast<int>(i) <= number;
      ++i) {
    add_line(res, "", messages[i]);
    if(i < actions.size())
      add_line(res, "  ", actions[i]);
  }
}

std::string or_no_reason(const std::string& res)
{
  return res.empty() ? "No reason given\n" : res;
}
}

std::string
FullPhysics::spurr_failure_message(const Spurr_Exception_Handling_Base& status,
                                   int success)
{
  std::string res;
  if(status.ts_status_inputcheck() != success)
    add_messages(res, status.ts_ncheckmessages(), status.ts_checkmessages(),
                 status.ts_actions());
  if(status.ts_status_calculation() != success) {
    add_line(res, "", status.ts_message());
    add_line(res, "  ", status.ts_trace_1());
    add_line(res, "  ", status.ts_trace_2());
    add_line(res, "  ", status.ts_trace_3());
  }
  return or_no_reason(res);
}

std::string FullPhysics::spurr_failure_message(
    const Spurr_Brdf_Output_Exception_Handling_Base& status)
{
  std::string res;
  add_messages(res, status.bs_noutputmessages(), status.bs_outputmessages());
  return or_no_reason(res);
}
