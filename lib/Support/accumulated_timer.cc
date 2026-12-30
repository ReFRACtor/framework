#include "accumulated_timer.h"
#include <sys/resource.h>

using namespace FullPhysics;

double FullPhysics::user_cpu_time()
{
  // The status isn't looked at: a destructor calls this, and getrusage
  // fails only for an argument it doesn't know
  struct rusage usage{};
  getrusage(RUSAGE_SELF, &usage);
  return static_cast<double>(usage.ru_utime.tv_sec) +
         static_cast<double>(usage.ru_utime.tv_usec) * 1e-6;
}

FunctionTimerR::~FunctionTimerR()
{
  const double elapsed = user_cpu_time() - start;
  at.elapsed_ += elapsed;
  if(auto_log) {
    Logger::info() << "Current: " << at.desc << " elapsed time " << elapsed
                   << "\n";
    Logger::info() << "Total:   " << at << "\n";
  }
}
