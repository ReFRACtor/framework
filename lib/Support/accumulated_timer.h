#pragma once
#include "printable.h"
#include "logger.h"
#include <boost/shared_ptr.hpp>

namespace FullPhysics {
//-----------------------------------------------------------------------
/// User CPU time this process has used so far, in seconds. All its
/// threads count, the time spent in the system doesn't.
//-----------------------------------------------------------------------
double user_cpu_time();

class FunctionTimer;
class FunctionTimerR;

/****************************************************************/ /**
  This is a simple timer class that can be used to accumulate the time
  spent in multiple calls to a function. You get a function timer from
  this class, which keeps track of the time that object exists and
  adds it to the elapsed time. The time is user CPU time, not wall
  clock time.

  Thread safety: none. The elapsed time is changed through const
  functions without a lock, so one timer can't be used from two threads.
*******************************************************************/
class AccumulatedTimer : public Printable<AccumulatedTimer> {
public:
  //-----------------------------------------------------------------------
  /// Create an AccumulatedTimer. The description is printed out when
  /// you print this object.
  //-----------------------------------------------------------------------

  explicit AccumulatedTimer(const std::string& Desc) : desc(Desc) {}

  //-----------------------------------------------------------------------
  /// Total elapsed time, in seconds.
  //-----------------------------------------------------------------------

  double elapsed() const { return elapsed_; }

  //-----------------------------------------------------------------------
  /// Reset elapsed time to 0.
  //-----------------------------------------------------------------------

  void reset_elapsed() { elapsed_ = 0.0; }

  //-----------------------------------------------------------------------
  /// Function timer
  //-----------------------------------------------------------------------

  FunctionTimer function_timer(bool Auto_log = false) const;
  void print(std::ostream& Os) const
  {
    Os << desc << " elapsed time " << elapsed();
  }
private:
  mutable double elapsed_{0.0};
  std::string desc;
  friend class FunctionTimerR;
};

/****************************************************************/ /**
  Helper class for AccumulatedTimer
*******************************************************************/
class FunctionTimerR {
public:
  FunctionTimerR(const AccumulatedTimer& At, bool Auto_log)
    : at(At), auto_log(Auto_log)
  {
  }
  ~FunctionTimerR();
  FunctionTimerR(const FunctionTimerR&) = delete;
  FunctionTimerR& operator=(const FunctionTimerR&) = delete;
private:
  const AccumulatedTimer& at;
  double start{user_cpu_time()};
  bool auto_log;
};

/****************************************************************/ /**
  Helper class for AccumulatedTimer
*******************************************************************/

class FunctionTimer {
public:
  FunctionTimer(const AccumulatedTimer& At, bool Auto_log)
    : p(new FunctionTimerR(At, Auto_log))
  {
  }
private:
  boost::shared_ptr<FunctionTimerR> p;
};

inline FunctionTimer AccumulatedTimer::function_timer(bool Auto_log) const
{
  return FunctionTimer(*this, Auto_log);
}
}
