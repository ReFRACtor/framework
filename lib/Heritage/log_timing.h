#ifndef LOG_TIMING_H
#define LOG_TIMING_H
#include "printable.h"
#include "connor_solver.h"
#include <boost/timer/timer.hpp>

namespace FullPhysics {

/****************************************************************/ /**
  This is a helper class that logs basic timing information to the
  Logger.
*******************************************************************/

class LogTiming : public Printable<LogTiming>, public Observer<ConnorSolver> {
public:
  LogTiming();
  ~LogTiming() override = default;
  void notify_update(const ConnorSolver& Solver) override;
  virtual void print(std::ostream& Os) const { Os << "LogTiming"; }
  virtual void write_to_log(const std::string& Prefix = "") const;
private:
  int number_divergent{-1};
  int number_iteration{-1};
  boost::timer::cpu_timer wall_clock;
  double cpu_factor;
  double speed_mhz;
  std::string cpu_model;
  std::string hostname;
  static const double cpu_reference_speed;
};
}

#endif
