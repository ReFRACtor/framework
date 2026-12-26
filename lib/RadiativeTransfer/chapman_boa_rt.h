#ifndef CHAPMAN_BOA_RT_H
#define CHAPMAN_BOA_RT_H
#include "radiative_transfer.h"
#include "atmosphere_standard.h"
#include "chapman_boa.h"
#include "spectral_bound.h"
#include "calculation_cache.h"
#include <memory>

namespace FullPhysics {
class ChapmanBoaRT;

class ChapmanBoaRTCache : public CalculationCacheIndexed<ChapmanBoaRT> {
public:
  ChapmanBoaRTCache() = default;
  ~ChapmanBoaRTCache() override = default;
  void fill_cache(const ChapmanBoaRT& C, int Spec_index) override;
  boost::shared_ptr<ChapmanBOA> chapman_boa;
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};

/****************************************************************/ /**
*******************************************************************/

class ChapmanBoaRT : public RadiativeTransfer {
public:
  ChapmanBoaRT(const boost::shared_ptr<AtmosphereStandard>& Atm,
               const blitz::Array<double, 1>& Sza);

  ChapmanBoaRT(const boost::shared_ptr<AtmosphereStandard>& Atm,
               const blitz::Array<double, 1>& Sza,
               const SpectralBound& Spec_bound);

  ~ChapmanBoaRT() override = default;

  int number_stokes() const override { return 1; }

  int number_spectrometer() const override
  {
    return sza.extent(blitz::firstDim);
  }

  //-----------------------------------------------------------------------
  /// Pointer to the Atmosphere class we are using.
  //-----------------------------------------------------------------------

  const boost::shared_ptr<AtmosphereStandard>& atmosphere_ptr() const
  {
    return atm;
  }

  // See description in base class
  Spectrum reflectance(const SpectralDomain& Spec_domain, int Spec_index,
                       bool Skip_jacobian = false) const override;
  blitz::Array<double, 2> stokes(const SpectralDomain& Spec_domain,
                                 int Spec_index) const override;
  ArrayAd<double, 2> stokes_and_jacobian(const SpectralDomain& Spec_domain,
                                         int Spec_index) const override;

  void print(std::ostream& Os, bool Short_form = false) const override;
  std::vector<boost::shared_ptr<GenericObject>> subobject_list() const override
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    res.emplace_back(atm);
    return res;
  }
private:
  friend ChapmanBoaRTCache;
  // The caches can't be copied (CacheInvalidatedObserver), so they are
  // held by pointer: the vector doesn't move them, and the atmosphere's
  // weak_ptr to each stays valid.
  mutable std::vector<std::unique_ptr<ChapmanBoaRTCache>> cache;

  /// Window range for use when picking refraction method
  SpectralBound spec_bound;

  /// Atmosphere object we are using.
  boost::shared_ptr<AtmosphereStandard> atm;

  void init();
  void init_cache(int N);
  /// Solar zenith angles per spectrometer
  blitz::Array<double, 1> sza;
  ChapmanBoaRT() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
  template<class Archive>
  void save(Archive& ar, const unsigned int version) const;
  template<class Archive> void load(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(ChapmanBoaRT);
#endif
