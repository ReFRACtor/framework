#include "log_timing.h"
#include "logger.h"
#include "fp_exception.h"
#include <regex>
#include <sys/resource.h>
#include <unistd.h>
#include <fstream>
#include <charconv>
#include <string>

using namespace FullPhysics;

namespace {
/// The whole string as a number, whatever the program's locale is.
double to_double(const std::string& S)
{
  double res = 0;
  const char* end = S.data() + S.size();
  const auto [last, err] = std::from_chars(S.data(), end, res);
  if(err != std::errc() || last != end) {
    Exception e;
    e << "'" << S << "' is not a number";
    throw e;
  }
  return res;
}
} // namespace

//-----------------------------------------------------------------------
/// This is the reference CPU speed that we normalize against. We
/// selected the speed of the scf-srv to use as a reference.
//-----------------------------------------------------------------------

const double LogTiming::cpu_reference_speed = 2992.497;

// See base class for description
void LogTiming::notify_update(const ConnorSolver& Solver)
{
  number_divergent = Solver.number_divergent();
  number_iteration = Solver.number_iteration();
  write_to_log("Iteration");
}

//-----------------------------------------------------------------------
/// Constructor.
//-----------------------------------------------------------------------

LogTiming::LogTiming()
{
  const int host_name_max = 1000;
  char hostnamebuf[host_name_max];
  int status = gethostname(hostnamebuf, host_name_max);
  if(status != 0)
    throw Exception("Call to gethostname failed");
  hostname = std::string(hostnamebuf);
  // The /proc/cpuinfo is Linux specific. If we can't find this file,
  // don't worry about it. We'll just use default values for
  // everything.
  cpu_model = "";
  speed_mhz = -1;
  try {
    std::ifstream proc("/proc/cpuinfo");
    if(proc.good()) {
      proc.exceptions(std::ifstream::badbit | std::ifstream::failbit |
                      std::ifstream::eofbit);
      std::string ln;
      std::smatch m;
      while(!std::regex_match(ln, m, std::regex("model name\\s*:\\s*(.*)")))
        getline(proc, ln);
      cpu_model = m[1].str();
      while(!std::regex_match(ln, m, std::regex("cpu MHz\\s*:\\s*(.*)")))
        getline(proc, ln);
      speed_mhz = to_double(m[1].str());
    }
  } catch(const std::ifstream::failure& e) {
    // Clear any partial initialization.
    cpu_model = "";
    speed_mhz = -1;
  }
  if(speed_mhz < 0)
    cpu_factor = 1.0; // Default to not doing CPU correction
  else
    cpu_factor = speed_mhz / cpu_reference_speed;
}

//-----------------------------------------------------------------------
/// Write data to disk.
//-----------------------------------------------------------------------

void LogTiming::write_to_log(const std::string& Prefix) const
{
  // Grab all the timing information at once, so we don't have
  // inconsistent times in the report.
  double wtime =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  struct rusage r_usage{};
  int status = getrusage(RUSAGE_SELF, &r_usage);
  if(status != 0)
    throw Exception("Call to getrusage failed");
  double utime = static_cast<double>(r_usage.ru_utime.tv_sec) +
                 static_cast<double>(r_usage.ru_utime.tv_usec) * 1e-6;
  double stime = static_cast<double>(r_usage.ru_stime.tv_sec) +
                 static_cast<double>(r_usage.ru_stime.tv_usec) * 1e-6;

  std::ostringstream log;
  log << "\n---------------------------------------------------------\n"
      << Prefix << " Timing\n";
  log << "Host:                    " << hostname << "\n";
  if(speed_mhz > 0)
    log << "CPU Model:               " << cpu_model << "\n"
        << "Speed:                   " << speed_mhz << " MHz\n"
        << "CPU Factor:              " << cpu_factor << "\n";
  else {
    log << "Couldn't get CPU model and speed. Assuming CPU Factor of 1\n"
        << "CPU Factor:              " << cpu_factor << "\n";
  }
  log << "Total Wall clock time:   " << wtime << " seconds\n"
      << "Total User time:         " << utime << " seconds\n"
      << "Total System time:       " << stime << " seconds\n";
  // /proc/self/status is Linux specific. If we can't find this file,
  // don't worry. We just write a message saying this isn't available.
  try {
    std::ifstream proc("/proc/self/status");
    proc.exceptions(std::ifstream::badbit | std::ifstream::failbit |
                    std::ifstream::eofbit);
    std::string ln;
    std::smatch m;
    while(!std::regex_match(ln, m, std::regex("VmPeak:\\s*(\\d+)\\s*kB")))
      getline(proc, ln);
    double t = to_double(m[1].str());
    log << "Virtual memory maximum:  " << (t / 1024) << " MB\n";
    while(!std::regex_match(ln, m, std::regex("VmSize:\\s*(\\d+)\\s*kB")))
      getline(proc, ln);
    t = to_double(m[1].str());
    log << "Virtual memory current:  " << (t / 1024) << " MB\n";
    while(!std::regex_match(ln, m, std::regex("VmHWM:\\s*(\\d+)\\s*kB")))
      getline(proc, ln);
    t = to_double(m[1].str());
    log << "Resident memory maximum: " << (t / 1024) << " MB\n";
    while(!std::regex_match(ln, m, std::regex("VmRSS:\\s*(\\d+)\\s*kB")))
      getline(proc, ln);
    t = to_double(m[1].str());
    log << "Resident memory current: " << (t / 1024) << " MB\n";
  } catch(const std::ifstream::failure& e) {
    log << "Memory usage information isn't available on this platform\n"
        << "(Available on Linux only)\n";
  }
  if(number_iteration > 0)
    log << "Number successful steps: " << number_iteration << "\n"
        << "Number divergent steps:  " << number_divergent << "\n"
        << "Total iteration:         " << number_iteration + number_divergent
        << "\n"
        << "Normalized wall clock time per iteration: "
        << wtime / (number_iteration + number_divergent) * cpu_factor
        << " seconds\n"
        << "Normalized user time per iteration:       "
        << utime / (number_iteration + number_divergent) * cpu_factor
        << " seconds\n"
        << "Normalized system time per iteration:     "
        << stime / (number_iteration + number_divergent) * cpu_factor
        << " seconds\n";
  log << "---------------------------------------------------------\n";
  Logger::info() << log.str();
}
