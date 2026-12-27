#include "fp_exception.h"
#include <atomic>
#include <cstdint>
#include <format>
#include <iterator>
#include <ranges>
#include <string>
#include <vector>
// The stack trace is a std::stacktrace where the standard library has one
// (CMake checks, defines FP_HAVE_STD_STACKTRACE for this file, and links
// libstdc++exp for gcc). Otherwise
// Boost.Stacktrace records the addresses, and gives addresses and exported
// names but no file and line. It is only used in this file, so the header
// stays light and only librefractor needs the link dependencies.
#ifdef FP_HAVE_STD_STACKTRACE
#include <dlfcn.h>
#include <stacktrace>
#else
#ifdef __APPLE__
#define BOOST_STACKTRACE_GNU_SOURCE_NOT_REQUIRED
#endif
#include <boost/stacktrace.hpp>
#endif

using namespace FullPhysics;

namespace {
std::atomic<bool> capture_stacktrace_flag{true};

#ifdef FP_HAVE_STD_STACKTRACE
using Trace = std::stacktrace;

//-----------------------------------------------------------------------
// The library or program an entry is in, or empty if dladdr doesn't know
// it. std::stacktrace gives no module, so a frame without debug
// information would otherwise show only a function name, or nothing.
//-----------------------------------------------------------------------

std::string module_of(const std::stacktrace_entry& E)
{
  Dl_info di;
  // A return address is just past the call, look up the call itself. An
  // address is what dladdr takes, so the integer to pointer cast is the
  // point.
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast,performance-no-int-to-ptr)
  const void* p = reinterpret_cast<const void*>(E.native_handle() - 1);
  if(E.native_handle() == 0 || !dladdr(p, &di) || !di.dli_fname)
    return "";
  return di.dli_fname;
}
#else
// The return addresses. Stored as void* for frame(void*) in stacktrace().
using Trace = std::vector<void*>;
#endif
}

void Exception::capture_stacktrace(bool V)
{
  capture_stacktrace_flag = V;
}
bool Exception::capture_stacktrace()
{
  return capture_stacktrace_flag;
}

//-----------------------------------------------------------------------
/// Record the stack at this point. Only the addresses are stored; symbol
/// lookup happens in stacktrace().
//-----------------------------------------------------------------------

void Exception::capture()
{
  if(!capture_stacktrace_flag)
    return;
  try {
#ifdef FP_HAVE_STD_STACKTRACE
    // Skip this function itself.
    d_->trace = std::make_shared<Trace>(std::stacktrace::current(1));
#else
    boost::stacktrace::stacktrace st(1, static_cast<std::size_t>(-1));
    auto tr = std::make_shared<Trace>();
    tr->reserve(st.size());
    for(const auto& f : st)
      // Never written through.
      // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
      tr->push_back(const_cast<void*>(f.address()));
    d_->trace = std::move(tr);
#endif
  } catch(...) {
    // A failure to get the stack trace shouldn't replace the error being
    // reported, so just go without one.
    d_->trace.reset();
  }
}

std::string Exception::stacktrace() const
{
  std::string res;
  if(!d_->trace)
    return res;
  const Trace& tr = *static_cast<const Trace*>(d_->trace.get());
  // As in capture(): a failure to make the text shouldn't replace the
  // error being reported.
  try {
#ifdef FP_HAVE_STD_STACKTRACE
    for(const auto [i, e] : std::views::enumerate(tr)) {
      // The unwinder's end marker, not a frame.
      if(e.native_handle() == static_cast<std::uintptr_t>(-1))
        break;
      const std::string desc = e.description();
      if(desc.empty())
        std::format_to(std::back_inserter(res), "{:2}# {:#x}", i,
                       e.native_handle());
      else
        std::format_to(std::back_inserter(res), "{:2}# {}", i, desc);
      if(!e.source_file().empty())
        std::format_to(std::back_inserter(res), " at {}:{}", e.source_file(),
                       e.source_line());
      else if(const std::string m = module_of(e); !m.empty())
        std::format_to(std::back_inserter(res), " in {}", m);
      res += '\n';
    }
#else
    for(const auto [i, p] : std::views::enumerate(tr))
      std::format_to(std::back_inserter(res), "{:2}# {}\n", i,
                     boost::stacktrace::to_string(boost::stacktrace::frame(p)));
#endif
  } catch(...) {
    res.clear();
  }
  return res;
}
