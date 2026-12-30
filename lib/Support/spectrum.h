#pragma once

#include "spectral_domain.h"
#include "spectral_range.h"

namespace FullPhysics {
/****************************************************************/ /**
  This is a full spectrum, which contains a SpectralRange and
  SpectralDomain. The SpectralRange has a value, possibly with
  associated Jacobian and/or uncertainty, and units. The
  SpectralDomain has the wavenumber/wavelength of the spectrum.

  Note that there are a few closely related classes, with similar 
  sounding names. See \ref spectrumdoxygen for a description of each
  of these.
*******************************************************************/
class Spectrum : public Printable<Spectrum> {
public:
  Spectrum(SpectralDomain Spec_domain, SpectralRange Spec_range);

  //-----------------------------------------------------------------------
  /// Spectral domain (i.e., wavenumber or wavelength).
  //-----------------------------------------------------------------------

  const SpectralDomain& spectral_domain() const { return spec_domain_; }
  SpectralDomain& spectral_domain() { return spec_domain_; }

  //-----------------------------------------------------------------------
  /// Spectral range (e.g, radiance values)
  //-----------------------------------------------------------------------

  const SpectralRange& spectral_range() const { return spec_range_; }
  SpectralRange& spectral_range() { return spec_range_; }

  //-----------------------------------------------------------------------
  /// Clones object into a new copy
  //-----------------------------------------------------------------------

  Spectrum clone() const { return *this; }

  virtual void print(std::ostream& Os) const { Os << "Spectrum"; }

  /// Default constructor needed for SWIG
  Spectrum() = default;
  // Put in virtual table, again for use by SWIG
  ~Spectrum() override = default;
  // A copy has its own data, as the parts do
  Spectrum(const Spectrum&) = default;
  Spectrum& operator=(const Spectrum&) = default;
  Spectrum(Spectrum&&) = default;
  Spectrum& operator=(Spectrum&&) = default;
private:
  SpectralDomain spec_domain_;
  SpectralRange spec_range_;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(Spectrum);
