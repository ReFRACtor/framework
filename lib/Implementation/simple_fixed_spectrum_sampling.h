#ifndef SIMPLE_FIXED_SPECTRUM_SAMPLING_H
#define SIMPLE_FIXED_SPECTRUM_SAMPLING_H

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

  ~SimpleFixedSpectrumSampling() override = default;

  //-----------------------------------------------------------------------
  /// Wave numbers to use for the given spectrometer.
  //-----------------------------------------------------------------------

  SpectralDomain spectral_domain(
      int spec_index, [[maybe_unused]] const SpectralDomain& Lowres_grid,
      [[maybe_unused]] const DoubleWithUnit& Edge_extension) const override
  {
    range_check(spec_index, 0, number_spectrometer());
    return spec_domain[static_cast<std::size_t>(spec_index)];
  }
  void print(std::ostream& Os) const override;
private:
  std::vector<SpectralDomain> spec_domain;
  SimpleFixedSpectrumSampling() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(SimpleFixedSpectrumSampling);
#endif
