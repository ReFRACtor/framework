#pragma once

#include "spectrum_sampling.h"
#include "fp_exception.h"
#include <vector>

namespace FullPhysics {
/****************************************************************/ /**
  This is a simple SpectrumSampling that is just a uniform
  sampling. This is useful for doing unit testing.

  Note that there are a few closely related classes, with similar 
  sounding names. See \ref spectrumdoxygen for a description of each
  of these.
*******************************************************************/
class SimpleFixedSpectrumSampling : public SpectrumSampling {
public:
  SimpleFixedSpectrumSampling(double wn_start, double wn_end, double wn_step);
  SimpleFixedSpectrumSampling(double wn_start1, double wn_end1, double wn_step1,
                              double wn_start2, double wn_end2, double wn_step2,
                              double wn_start3, double wn_end3,
                              double wn_step3);

  //-----------------------------------------------------------------------
  /// Wave numbers to use for the given spectrometer.
  //-----------------------------------------------------------------------

  SpectralDomain spectral_domain(
      int sensor_index, [[maybe_unused]] const SpectralDomain& Lowres_grid,
      [[maybe_unused]] const DoubleWithUnit& Edge_extension) const override
  {
    range_check(sensor_index, 0, number_spectrometer());
    return spec_domain[static_cast<std::size_t>(sensor_index)];
  }
  void print(std::ostream& Os) const override;
private:
  std::vector<SpectralDomain> spec_domain;
  SimpleFixedSpectrumSampling() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(SimpleFixedSpectrumSampling);
