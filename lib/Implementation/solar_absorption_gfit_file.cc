#include "solar_absorption_gfit_file.h"
#include "fp_serialize_support.h"
#include "fp_exception.h"
#include "linear_interpolate.h"

using namespace FullPhysics;
using namespace blitz;
template<class Archive>
void SolarAbsorptionGfitFile::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SolarAbsorptionSpectrum) & FP_NVP_(line_list_file) &
      FP_NVP_(fraction_solar_diameter);
}

FP_IMPLEMENT(SolarAbsorptionGfitFile);

#ifdef HAVE_LUA
#include "register_lua.h"

// clang-format off
REGISTER_LUA_DERIVED_CLASS(SolarAbsorptionGfitFile, SolarAbsorptionSpectrum)
.def(luabind::constructor<const std::string&, double>())
REGISTER_LUA_END()
// clang-format on
#endif

extern "C" {
void solar_pts(const int* lunr, const char* filename, const int* filename_len,
               const double* fzero, const double* grid, const double* frac,
               double* spts, const int* ncp, int* status);
}

//-----------------------------------------------------------------------
/// Read the given line list file, and use for calculating the solar
/// absorption spectrum.
///
/// \param Line_list_file Line list file
/// \param Fraction_solar_diameter Fraction of Solar diameter viewed.
//-----------------------------------------------------------------------

SolarAbsorptionGfitFile::SolarAbsorptionGfitFile(
    const std::string& Line_list_file, double Fraction_solar_diameter)
  : line_list_file_(Line_list_file),
    fraction_solar_diameter_(Fraction_solar_diameter)
{
}

//-----------------------------------------------------------------------
/// Print description of object.
//-----------------------------------------------------------------------

void SolarAbsorptionGfitFile::print(std::ostream& Os) const
{
  Os << "Solar Absorption GFIT File:\n"
     << "  Fraction solar diameter: " << fraction_solar_diameter_;
}

// See base class for description.
Spectrum SolarAbsorptionGfitFile::solar_absorption_spectrum(
    const SpectralDomain& spec_domain) const
{
  // Set up inputs to match our grid
  // Convert to wavenumber regardless of the input grid units,
  // Find the mean spacing which might vary if converted from wavenumbers
  // As long as we abs the difference it should not matter the order
  // Grid used inside of routine is computed as:
  //  V(i) = fzero + i * grid       i = 1,NCP
  Array<double, 1> wavenumbers = spec_domain.wavenumber();
  // The grid spacing needs two points
  if(wavenumbers.rows() < 2) {
    Exception e;
    e << "SolarAbsorptionGfitFile needs at least 2 spectral points, got "
      << wavenumbers.rows();
    throw e;
  }

  Array<double, 1> wn_1 = wavenumbers(Range(1, wavenumbers.rows() - 1));
  Array<double, 1> wn_0 = wavenumbers(Range(0, wavenumbers.rows() - 2));

  Array<double, 1> spacing(abs(wn_1 - wn_0));
  double grid = mean(spacing);
  // One grid with the mean spacing stands for all the points. A grid uniform
  // in wavelength is near enough to that, one with a gap (several windows) is
  // not: the solar lines would be sampled at the spacing of the gap.
  const double max_ratio = 1.5;
  if(max(spacing) > max_ratio * grid || min(spacing) * max_ratio < grid) {
    Exception e;
    e << "SolarAbsorptionGfitFile needs a spectral domain with nearly uniform "
      << "spacing. The spacing goes from " << min(spacing) << " to "
      << max(spacing) << " cm^-1, with a mean of " << grid
      << " cm^-1. Use one call for each window.";
    throw e;
  }
  double fzero = min(wavenumbers);
  int ncp = spec_domain.data().rows();

  int lunr = 99;
  int file_len = static_cast<int>(line_list_file_.length());

  // solar_pts numbers its points from 1, so it is given the point one
  // grid step below the first one we want: its point i (1-based) is
  // then at fzero + (i-1) * grid, which matches spts_grid below.
  double fzero_fortran = fzero - grid;
  Array<double, 1> spts_calc(ncp); // output array
  int status = 0;
  solar_pts(&lunr, line_list_file_.c_str(), &file_len, &fzero_fortran, &grid,
            &fraction_solar_diameter_, spts_calc.dataFirst(), &ncp, &status);
  if(status != 0) {
    // The Fortran returns a status rather than stopping the process;
    // the numbers are listed in solar_pts.
    Exception e;
    e << "SolarAbsorptionGfitFile can't read the solar line list "
      << line_list_file_ << ": ";
    switch(status) {
    case 1:
      e << "no spectral points were asked for";
      break;
    case 2:
      e << "the last three characters of its name must be the record length";
      break;
    case 3:
      e << "the file can't be found";
      break;
    case 4:
      e << "its size is not divisible by the record length "
        << line_list_file_.substr(line_list_file_.size() - 3);
      break;
    case 5:
      e << "the record length "
        << line_list_file_.substr(line_list_file_.size() - 3)
        << " in its name is not 108";
      break;
    case 6:
      e << "the file can't be opened";
      break;
    default:
      e << "status " << status;
    }
    throw e;
  }

  // Interpolate back to input grid
  Array<double, 1> spts_grid(ncp);
  for(int wn_idx = 0; wn_idx < ncp; wn_idx++) {
    spts_grid(wn_idx) = fzero + wn_idx * grid;
  }

  LinearInterpolate<double, double> spts_interp(
      spts_grid.dataFirst(), spts_grid.dataFirst() + spts_grid.rows(),
      spts_calc.dataFirst());

  Array<double, 1> spts_out(spec_domain.data().rows());
  for(int wn_idx = 0; wn_idx < spec_domain.data().rows(); wn_idx++) {
    spts_out(wn_idx) = spts_interp(wavenumbers(wn_idx));
  }

  return Spectrum(spec_domain, SpectralRange(spts_out, units::dimensionless));
}
