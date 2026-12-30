%include <std_vector.i>
%include "fp_common.i"

%{
#include "spectrum.h"
#include <boost/make_shared.hpp>
%}
%base_import(generic_object)
%import "spectral_domain.i"
%import "spectral_range.i"

%template(vector_spectrum) std::vector<FullPhysics::Spectrum>;
%fp_shared_ptr(FullPhysics::Spectrum)
namespace FullPhysics {
class Spectrum : public GenericObject {
public:
  std::string print_to_string() const;
  std::string print_parent() const;
  Spectrum(const SpectralDomain& Spec_domain, 
           const SpectralRange& Spec_range);
  %python_attribute(spectral_domain, SpectralDomain)
  // The data of the spectrum itself, not a copy, so that a SpectrumEffect
  // written in Python can change the spectrum it is given.
  %extend {
    boost::shared_ptr<FullPhysics::SpectralRange> _v_spectral_range() const {
      const FullPhysics::SpectralRange& r = $self->spectral_range();
      return boost::make_shared<FullPhysics::SpectralRange>
        (r.data_ad(), r.units(), r.uncertainty());
    }
  }
  %pickle_serialization();
  %pythoncode {
@property
def spectral_range(self):
    return self._v_spectral_range()

@property
def wavenumber(self):
    return self.spectral_domain.wavenumber()

@property
def wavelength(self):
    return self.spectral_domain.wavelength()

@property
def value(self):
    return self.spectral_range.data

@property
def units(self):
    return self.spectral_range.units

}
  // A deep copy of everything, the uncertainty and sample index too
  %extend {
    Spectrum copy() const { return $self->clone(); }
  }

};
}

