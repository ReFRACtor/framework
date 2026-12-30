#pragma once
#include "logger.h"
#include <iostream>

namespace FullPhysics {
/****************************************************************/ /**
  This is the implementation of the Logger used for the Full Physics 
  program. This just writes to stdout or stderr, filtering by the
  level, and adding in a leading label (e.g., "INFO").
*******************************************************************/
class FpLogger : public LogImp {
public:
  //-----------------------------------------------------------------------
  /// Constructor.
  //-----------------------------------------------------------------------

  explicit FpLogger(log_level Verbosity_level = LogImp::DEBUG)
    : FpLogger(static_cast<int>(Verbosity_level))
  {
  }
  // The level as a number, for Lua and Python
  explicit FpLogger(int Verbosity_level) : verbosity_level_(Verbosity_level) {}
  void flush(log_level l) override;
  std::ostream* stream() override { return &std::cout; }
private:
  int verbosity_level_;
};
}
