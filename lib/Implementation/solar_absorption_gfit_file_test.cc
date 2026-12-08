#include "solar_absorption_gfit_file.h"
#include "unit_test_support.h"
#include "fp_exception.h"
#include "expected_failure_support.h"
#include <fstream>
#include <iostream>
using namespace FullPhysics;
using namespace blitz;

namespace {
// The Fortran reader (solar_absorption_gfit_file_f.F90:206-230) ends the
// whole process with STOP when the file is missing or its size is not a
// multiple of the record length in the last three characters of its
// name (bug 4), and a non-numeric name ending is a Fortran read error.
// This checks those conditions first, so a wrong path fails the case
// instead of ending test_all.
bool safe_to_call_fortran(const std::string& Fname, int Ncp)
{
  std::ifstream in(Fname, std::ios::binary | std::ios::ate);
  if(!in.good()) {
    BOOST_ERROR("solar line list " << Fname << " can't be opened");
    return false;
  }
  long size = in.tellg();
  if(Fname.size() < 3 || Fname.substr(Fname.size() - 3) != "108" ||
     size <= 0 || size % 108 != 0) {
    BOOST_ERROR("solar line list " << Fname << " has size " << size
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

// Disabled because it crashes in subroutine solar_pts in the Fortran implementation
BOOST_AUTO_TEST_CASE(basic, * boost::unit_test::disabled())
{
  double frac = 1.00;
  SolarAbsorptionGfitFile sol_abs_file(test_data_dir() + "/../input/common/input/solar/solar_merged.108", frac);

  blitz::Array<double, 1> wn;
  blitz::Array<double, 1> sabs_expt;

  IfstreamCs abs_expected_file(test_data_dir() + "/expected/solar_absorption_gfit_file/absorption");
  abs_expected_file >> wn >> sabs_expt;

  blitz::Array<double, 1> res(sol_abs_file.solar_absorption_spectrum(wn).spectral_range().data());

  // Write out if we need to for debugging or to update expected results.
  if(false) {
    std::cerr << std::setprecision(20) << std::scientific
	      << "#  Wave number to calculate at\n"
	      << wn << "\n"
	      << "# Expected absorption value\n"
	      << res << "\n";
  }

  BOOST_CHECK_MATRIX_CLOSE_TOL(sabs_expt, res, 1e-4);
}

// Origin: plan FT4, triage B9. What can be checked without the Fortran:
// the constructor, the accessor, print and serialization.
BOOST_AUTO_TEST_CASE(no_fortran)
{
  SolarAbsorptionGfitFile s(test_data_dir() + line_list, 0.5);
  BOOST_CHECK_EQUAL(s.fraction_solar_diameter(), 0.5);
  std::ostringstream os;
  os << s;
  BOOST_CHECK(os.str().find("Solar Absorption GFIT File") != std::string::npos);
  BOOST_CHECK(os.str().find("Fraction solar diameter: 0.5") != std::string::npos);
  SolarAbsorptionGfitFile sdef(test_data_dir() + line_list);
  BOOST_CHECK_EQUAL(sdef.fraction_solar_diameter(), 1.0);
  if(!have_serialize_supported())
    return;
  boost::shared_ptr<SolarAbsorptionGfitFile> sp =
    boost::make_shared<SolarAbsorptionGfitFile>(test_data_dir() + line_list, 0.5);
  std::string d = serialize_write_string(sp);
  boost::shared_ptr<SolarAbsorptionGfitFile> sr =
    serialize_read_string<SolarAbsorptionGfitFile>(d);
  BOOST_CHECK_EQUAL(sr->fraction_solar_diameter(), 0.5);
  BOOST_CHECK_EQUAL(serialize_write_string(sr), d);
}

// Origin: plan FT4, triage B9, bugs 4 and 24. The disabled case "basic"
// with the line list's real path (input/common/input/, bug 4's path
// fixed), the preconditions of the Fortran STOP checked first.
// bug 24: the values differ from expected/solar_absorption_gfit_file/
// absorption by up to 1.0e-3 (relative and absolute: the values are
// about 1), against the case's tolerance of 1e-4; stale expected values
// or a changed line list, not known which. Checked here at both
// tolerances, the 1e-4 one an expected failure.
BOOST_AUTO_TEST_CASE(absorption_real_path,
                     *boost::unit_test::expected_failures(1))
{
  Array<double, 1> wn, sabs_expt;
  IfstreamCs abs_expected_file(test_data_dir() + "/expected/solar_absorption_gfit_file/absorption");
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
  BOOST_CHECK_MATRIX_CLOSE_TOL(sabs_expt, res, 2e-3);
  BOOST_CHECK_MATRIX_CLOSE_TOL(sabs_expt, res, 1e-4);
  // The same grid in micron gives the same spectrum: the reader converts
  // to wavenumber
  Array<double, 1> um(1e4 / wn);
  Spectrum s2 = sol_abs_file.solar_absorption_spectrum
    (SpectralDomain(um, units::micron));
  BOOST_CHECK_MATRIX_CLOSE_TOL(s2.spectral_range().data(), res, 1e-6);
  check_expected_failures(1);
}

BOOST_AUTO_TEST_SUITE_END()
