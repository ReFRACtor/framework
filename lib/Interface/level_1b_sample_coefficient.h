#pragma once
#include "level_1b.h"
#include "spectral_domain.h"
#include "array_ad.h"
#include "polynomial_eval.h"
#include <blitz/array.h>
#include <stdint.h>
#include <cmath>

namespace FullPhysics {
/****************************************************************/ /**
  This is used to wrap the nominal Level 1B file reader.
  It creates the required SpectralDomain from the given
  coefficients.
  It calculautes the wavelength/wavenumber as follows:
  f(x) = coeff[0] + coeff[1]*x + coeff[2]*x^2 ... + coeff[n-1]*x^(n-1)
  Where n is spectral_coefficient length.

  The x values are the ones spectral_variable gives.
*******************************************************************/
class Level1bSampleCoefficient : public Level1b {

public:
  //-----------------------------------------------------------------------
  /// Number of samples of data corresponding to the sample_grid size for
  //  a given instrument channel
  //-----------------------------------------------------------------------

  virtual int number_sample(int sensor_index) const = 0;

  //-----------------------------------------------------------------------
  /// Returns coefficients for an equation describing the special domain
  /// used to translate radiance value indexes to their corresponding
  /// spectral grid. (ie wavenumber, wavelength, etc)
  /// The meaning of these coefficients will be specific to the instrument
  /// that measured the data.
  //-----------------------------------------------------------------------

  virtual ArrayWithUnit<double, 1>
  spectral_coefficient(int sensor_index) const = 0;

  //-----------------------------------------------------------------------
  /// Return the spectral coefficient variable values that should be
  /// evaluated at each sample index. In a simple case this might just be
  /// a zero based or one based indexing of the samples.
  //-----------------------------------------------------------------------

  virtual blitz::Array<double, 1> spectral_variable(int sensor_index) const = 0;

  //-----------------------------------------------------------------------
  /// Returns the sample grid (ie wavenumber, wavelength, etc) for the
  /// corresponding radiance values.
  /// The meaning of these coefficients will be specific to the instrument
  /// that measured the data.
  //-----------------------------------------------------------------------

  SpectralDomain sample_grid(int sensor_index) const override;

  //-----------------------------------------------------------------------
  /// Print description of object.
  //-----------------------------------------------------------------------

  void print(std::ostream& Os) const override
  {
    Os << "Level1bSampleCoefficient";
  }
private:
  FP_SERIALIZABLE();
};
} // End of FullPhysics namespace

FP_EXPORT_KEY(Level1bSampleCoefficient);
