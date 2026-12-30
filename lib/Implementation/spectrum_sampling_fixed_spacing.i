%include "fp_common.i"
%{
#include "spectrum_sampling_fixed_spacing.h"
%}
%base_import(spectrum_sampling)
%import "array_with_unit.i"
%import "spectral_domain.i"
%fp_shared_ptr(FullPhysics::SpectrumSamplingFixedSpacing);
namespace FullPhysics {
class SpectrumSamplingFixedSpacing : public SpectrumSampling {
public:
  SpectrumSamplingFixedSpacing(const ArrayWithUnit<double, 1>& Spec_spacing);
  virtual SpectralDomain spectral_domain(int sensor_index,
		 const SpectralDomain& Lowres_grid, 
		 const DoubleWithUnit& Edge_extension) const;
  %pickle_serialization();
};
}
