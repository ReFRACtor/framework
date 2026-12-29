#include "solar_absorption_gfit_file.h"
#include "unit_test_support.h"
#include "fp_exception.h"
#include <fstream>
#include <functional>
#include <sys/wait.h>
#include <unistd.h>
#include <iostream>
using namespace FullPhysics;
using namespace blitz;

namespace {
// Checks the line list before the Fortran reads it, so a wrong path
// fails the case with the file's name. (Until F0 step 9a, bug 4, the
// Fortran ended the whole process with STOP instead of returning an
// error.)
bool safe_to_call_fortran(const std::string& Fname, int Ncp)
{
  std::ifstream in(Fname, std::ios::binary | std::ios::ate);
  if(!in.good()) {
    BOOST_ERROR("solar line list " << Fname << " can't be opened");
    return false;
  }
  long size = in.tellg();
  if(Fname.size() < 3 || Fname.substr(Fname.size() - 3) != "108" || size <= 0 ||
     size % 108 != 0) {
    BOOST_ERROR("solar line list "
                << Fname << " has size " << size
                << ", not a multiple of the record length 108");
    return false;
  }
  if(Ncp < 2) {
    BOOST_ERROR("the Fortran stops for fewer than 1 point, and the C++ "
                "needs 2 for the grid spacing");
    return false;
  }
  return true;
}
const std::string line_list = "../../../input/common/input/solar_merged.108";
}

BOOST_FIXTURE_TEST_SUITE(solar_absorption_gfit_file, GlobalFixture)

// Origin: plan FT4, triage B9. What can be checked without the Fortran:
// the constructor, the accessor, print and serialization.
BOOST_AUTO_TEST_CASE(no_fortran)
{
  SolarAbsorptionGfitFile s(test_data_dir() + line_list, 0.5);
  BOOST_CHECK_EQUAL(s.fraction_solar_diameter(), 0.5);
  std::ostringstream os;
  os << s;
  BOOST_CHECK(os.str().contains("Solar Absorption GFIT File"));
  BOOST_CHECK(os.str().contains("Fraction solar diameter: 0.5"));
  SolarAbsorptionGfitFile sdef(test_data_dir() + line_list);
  BOOST_CHECK_EQUAL(sdef.fraction_solar_diameter(), 1.0);
  boost::shared_ptr<SolarAbsorptionGfitFile> sp =
      boost::make_shared<SolarAbsorptionGfitFile>(test_data_dir() + line_list,
                                                  0.5);
  std::string d = serialize_write_string(sp);
  boost::shared_ptr<SolarAbsorptionGfitFile> sr =
      serialize_read_string<SolarAbsorptionGfitFile>(d);
  BOOST_CHECK_EQUAL(sr->fraction_solar_diameter(), 0.5);
  BOOST_CHECK_EQUAL(serialize_write_string(sr), d);
}

// Origin: plan FT4, triage B9, bugs 4 and 24. The disabled case "basic"
// with the line list's real path (input/common/input/, bug 4's path
// fixed), the preconditions of the Fortran STOP checked first.
// Origin: F0 step 9, bug 24. The values were those of the next grid
// point (1.0e-3 from the expected file); with the grid fixed they agree
// to about 2e-12.
BOOST_AUTO_TEST_CASE(absorption_real_path)
{
  Array<double, 1> wn, sabs_expt;
  IfstreamCs abs_expected_file(
      test_data_dir() + "/expected/solar_absorption_gfit_file/absorption");
  abs_expected_file >> wn >> sabs_expt;
  std::string fname = test_data_dir() + line_list;
  if(!safe_to_call_fortran(fname, wn.rows()))
    return;
  SolarAbsorptionGfitFile sol_abs_file(fname, 1.0);
  SpectralDomain sd(wn, units::inv_cm);
  Spectrum s = sol_abs_file.solar_absorption_spectrum(sd);
  BOOST_CHECK(s.spectral_range().units() == units::dimensionless);
  BOOST_CHECK_MATRIX_CLOSE(s.spectral_domain().data(), wn);
  Array<double, 1> res(s.spectral_range().data());
  BOOST_CHECK_MATRIX_CLOSE_TOL(sabs_expt, res, 1e-10);
  // The same grid in micron gives the same spectrum: the reader converts
  // to wavenumber
  Array<double, 1> um(1e4 / wn);
  Spectrum s2 =
      sol_abs_file.solar_absorption_spectrum(SpectralDomain(um, units::micron));
  BOOST_CHECK_MATRIX_CLOSE_TOL(s2.spectral_range().data(), res, 1e-6);
}

namespace {
// Runs F in a child process: 0 if it threw an Exception whose message
// has Msg, 1 if it threw another, 2 if it returned. A Fortran STOP ends
// the child (status 0, or a signal), which the caller sees too.
int status_in_child(const std::function<void()>& F, const std::string& Msg)
{
  std::cout.flush();
  std::cerr.flush();
  pid_t pid = fork();
  if(pid == 0) {
    int res = 2;
    try {
      F();
    } catch(const Exception& e) {
      res = (std::string(e.what()).contains(Msg) ? 0 : 1);
    } catch(...) {
      res = 1;
    }
    _exit(10 + res);
  }
  int wstatus;
  waitpid(pid, &wstatus, 0);
  if(WIFEXITED(wstatus))
    return WEXITSTATUS(wstatus);
  return -WTERMSIG(wstatus);
}
}

// Origin: F0 step 9a, bug 4. The Fortran reader ended the process with
// STOP (status 0) on a missing line list, a size that isn't a multiple
// of the record length, a record length other than 108, or no points;
// each is now an Exception. Run in a child process, since before the
// fix each one ended test_all.
BOOST_AUTO_TEST_CASE(bad_line_list_is_an_exception)
{
  Array<double, 1> wn(3);
  wn = 5000.0, 5000.01, 5000.02;
  SpectralDomain sd(wn, units::inv_cm);
  std::string missing = test_data_dir() + "in/no_such_solar_list.108";
  BOOST_CHECK_EQUAL(
      status_in_child(
          [&] {
            SolarAbsorptionGfitFile(missing, 1.0).solar_absorption_spectrum(sd);
          },
          "no_such_solar_list.108"),
      10);
  // A file whose size isn't a multiple of 108
  std::string bad_size = "solar_absorption_gfit_bad_size.108";
  {
    std::ofstream out(bad_size);
    out << "not a line list\n";
  }
  add_file_to_cleanup(bad_size);
  BOOST_CHECK_EQUAL(status_in_child(
                        [&] {
                          SolarAbsorptionGfitFile(bad_size, 1.0)
                              .solar_absorption_spectrum(sd);
                        },
                        "not divisible by the record length 108"),
                    10);
  // A record length other than 108 in the name
  std::string bad_reclen = "solar_absorption_gfit_bad_reclen.100";
  {
    std::ofstream out(bad_reclen);
    out << std::string(200, ' ');
  }
  add_file_to_cleanup(bad_reclen);
  BOOST_CHECK_EQUAL(status_in_child(
                        [&] {
                          SolarAbsorptionGfitFile(bad_reclen, 1.0)
                              .solar_absorption_spectrum(sd);
                        },
                        "record length 100"),
                    10);
  // A name that doesn't end in the record length
  std::string no_reclen = "solar_absorption_gfit_no_reclen.txt";
  {
    std::ofstream out(no_reclen);
    out << std::string(216, ' ');
  }
  add_file_to_cleanup(no_reclen);
  BOOST_CHECK_EQUAL(status_in_child(
                        [&] {
                          SolarAbsorptionGfitFile(no_reclen, 1.0)
                              .solar_absorption_spectrum(sd);
                        },
                        "record length"),
                    10);
  // Fewer than two points: no grid spacing
  Array<double, 1> wn1(1);
  wn1 = 5000.0;
  SpectralDomain sd1(wn1, units::inv_cm);
  BOOST_CHECK_EQUAL(status_in_child(
                        [&] {
                          SolarAbsorptionGfitFile(missing, 1.0)
                              .solar_absorption_spectrum(sd1);
                        },
                        "at least 2 spectral points"),
                    10);
}

// The mean spacing stands for the whole grid. With a gap between two
// windows the lines were calculated at a spacing far too coarse.
// Origin: review pass 1, I3
BOOST_AUTO_TEST_CASE(grid_with_a_gap)
{
  Array<double, 1> wn(6);
  wn = 5000.0, 5000.01, 5000.02, 5010.0, 5010.01, 5010.02;
  std::string fname = test_data_dir() + line_list;
  if(!safe_to_call_fortran(fname, wn.rows()))
    return;
  SolarAbsorptionGfitFile s(fname, 1.0);
  CHECK_THROW_EXCEPTION_CONTAINS(
      s.solar_absorption_spectrum(SpectralDomain(wn, units::inv_cm)),
      "nearly uniform spacing");
  // Uniform in wavelength over 2% is near enough
  Array<double, 1> wl(1000);
  firstIndex i1;
  wl = 2.0 + 4e-5 * i1;
  BOOST_CHECK_NO_THROW(
      s.solar_absorption_spectrum(SpectralDomain(wl, units::micron)));
}

BOOST_AUTO_TEST_SUITE_END()
