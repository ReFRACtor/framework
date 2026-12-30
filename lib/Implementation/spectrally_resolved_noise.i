%include "fp_common.i"

%{
#include "spectrally_resolved_noise.h"
%}
%base_import(noise_model)

%fp_shared_ptr(FullPhysics::SpectrallyResolvedNoise);

namespace FullPhysics {
class SpectrallyResolvedNoise : public NoiseModel {
public:
  SpectrallyResolvedNoise(boost::shared_ptr<NoiseModel> Base_model);
  virtual blitz::Array<double, 1> uncertainty(int Sensor_index, const blitz::Array<double, 1>& Radiance) const;
  virtual void set_noise_coefficients(int Sensor_index, const blitz::Array<double, 1> Noise_coeff);
  %pickle_serialization();
};
}
