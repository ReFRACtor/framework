#include "logger.h"
#include "accumulated_timer.h"
#include "fp_exception.h"
#include <boost/make_shared.hpp>
#include <utility>

using namespace FullPhysics;

using namespace FullPhysics;
#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(LogImp)
.enum_("log_level")
[
 luabind::value("DEBUG", LogImp::DEBUG),
 luabind::value("INFO", LogImp::INFO),
 luabind::value("WARNING", LogImp::WARNING),
 luabind::value("ERROR", LogImp::ERROR),
 luabind::value("FATAL", LogImp::FATAL)
]
REGISTER_LUA_END()


typedef void (*f1)(const boost::shared_ptr<LogImp>& imp);
REGISTER_LUA_CLASS(Logger)
.scope
[
 luabind::def("set_implementation", ((f1) &Logger::set_implementation))
]
REGISTER_LUA_END()
// clang-format on
#endif

//-----------------------------------------------------------------------
/// Return the instance of the Logger.
//-----------------------------------------------------------------------

Logger& Logger::instance()
{
  static Logger l;
  return l;
}

//-----------------------------------------------------------------------
/// Create a new timer
//-----------------------------------------------------------------------

void Logger::create_timer(const std::string& Desc)
{
  instance().timer_ = boost::make_shared<AccumulatedTimer>(Desc);
}

//-----------------------------------------------------------------------
/// Write to a log.
//-----------------------------------------------------------------------

void LogImp::write(log_level l, const std::string& v)
{
  os << v;
  if(v.contains("\n"))
    flush(l);
}

extern "C" {
void lg_write_log_wrap(const int* level, const char* s, const int* s_len);
}

void lg_write_log_wrap(const int* level, const char* s, const int* s_len)
{
  Logger::log(static_cast<LogImp::log_level>(*level))
      << std::string(s, static_cast<std::size_t>(*s_len)) << "\n";

  // Throw exception here since a FATAL from fortran code really indicates
  // that codes should have ended
  if(*level == std::to_underlying(LogImp::FATAL))
    throw Exception(std::string(s, static_cast<std::size_t>(*s_len)));
}
