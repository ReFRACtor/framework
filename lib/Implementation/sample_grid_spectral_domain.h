#ifndef SAMPLE_GRID_SPECTRAL_DOMAIN_H
#define SAMPLE_GRID_SPECTRAL_DOMAIN_H
#include "sample_grid_imp_base.h"
#include "spectral_domain.h"
#include "unit.h"
#include "sub_state_vector_array.h"

namespace FullPhysics {
/****************************************************************/ /**
  This is an implementation of SampleGrid that uses a
  SpectralDomain to store the wavenumbers.

  Note that there are two minor variations of the sample grid
  spectral domain. The first wavenumber returned can either be the
  spectral domain at the value of "1", or a value of "0". By
  convention, the index is 1 based for GOSAT and OCO, but 0 based
  for FTS.
*******************************************************************/
class SampleGridSpectralDomain : virtual public SampleGridImpBase {
public:
  SampleGridSpectralDomain(const SpectralDomain& Spec_domain,
                           const std::string& Band_name);

  ~SampleGridSpectralDomain() override = default;

  std::string sub_state_identifier() const override
  {
    return "sample_grid/" + band_name_;
  }

  SpectralDomain sample_grid() const override;
  void print(std::ostream& Os) const override;
private:
  SpectralDomain spec_domain;
  std::string band_name_;
  SampleGridSpectralDomain() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}
#endif

FP_EXPORT_KEY(SampleGridSpectralDomain);
