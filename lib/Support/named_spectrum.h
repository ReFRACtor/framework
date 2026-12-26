#ifndef NAMED_SPECTRUM_H
#define NAMED_SPECTRUM_H

#include "spectrum.h"
#include "observer.h"

namespace FullPhysics {
/****************************************************************/ /**
 Adds name and spec index fields to a Spectrum. Useful for sending
 Spectrum files to output files.
*******************************************************************/
class NamedSpectrum : public Spectrum {
public:
  //-----------------------------------------------------------------------
  /// Constructor.
  //-----------------------------------------------------------------------

  NamedSpectrum(const SpectralDomain& Spec_domain,
                const SpectralRange& Spec_range, const std::string& Name,
                int Index)
    : Spectrum(Spec_domain, Spec_range), name_(Name), index_(Index)
  {
  }

  NamedSpectrum(const Spectrum& Spec, const std::string& Name, int Index)
    : Spectrum(Spec.spectral_domain(), Spec.spectral_range()), name_(Name),
      index_(Index)
  {
  }

  //-----------------------------------------------------------------------
  /// Name that makes this a named spectrum
  //-----------------------------------------------------------------------

  virtual const std::string& name() const { return name_; }

  //-----------------------------------------------------------------------
  /// An reference index for the spectrum, ie a spectrometer index
  //-----------------------------------------------------------------------

  virtual int index() const { return index_; }

  void print(std::ostream& Os) const override
  {
    Os << "NamedSpectrum:" << '\n'
       << "  name: " << name_ << '\n'
       << "  index: " << index_;
  }

  /// Default constructor needed for SWIG
  NamedSpectrum() = default;

private:
  std::string name_;
  int index_ = 0;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};

using NamedSpectrumPtr = boost::shared_ptr<NamedSpectrum>;
using NamedSpectrumPtrVec = std::vector<boost::shared_ptr<NamedSpectrum>>;
using ObserverNamedSpectrum = Observer<NamedSpectrum>;
using ObserverPtrNamedSpectrum = Observer<boost::shared_ptr<NamedSpectrum>>;
using ObserverNamedSpectrumVector =
    Observer<std::vector<boost::shared_ptr<NamedSpectrum>>>;
}

FP_EXPORT_KEY(NamedSpectrum);
FP_EXPORT_OBSERVER_KEY(NamedSpectrum);
FP_EXPORT_OBSERVER_KEY(NamedSpectrumPtr);
FP_EXPORT_OBSERVER_KEY(NamedSpectrumPtrVec);
#endif
