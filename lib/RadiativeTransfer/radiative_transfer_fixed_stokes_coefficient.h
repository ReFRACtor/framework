#ifndef RADIATIVE_TRANSFER_FIXED_STOKES_COEFFICIENT_H
#define RADIATIVE_TRANSFER_FIXED_STOKES_COEFFICIENT_H
#include "radiative_transfer.h"
#include "observer.h"
#include "named_spectrum.h"
#include "stokes_coefficient.h"

namespace FullPhysics {
/****************************************************************/ /**
  For GOSAT and OCO, we have a set of stokes coefficients to go from
  Stokes vector to radiation. This class captures that common behavior.
*******************************************************************/

class RadiativeTransferFixedStokesCoefficient
  : public RadiativeTransfer,
    public Observable<std::vector<boost::shared_ptr<NamedSpectrum>>> {
public:
  ~RadiativeTransferFixedStokesCoefficient() override = default;

  //-----------------------------------------------------------------------
  /// Stokes coefficients used to go from Stokes vector to scalar
  /// reflectance.
  //-----------------------------------------------------------------------

  const boost::shared_ptr<StokesCoefficient>& stokes_coefficient() const
  {
    return stokes_coef;
  }

  //-----------------------------------------------------------------------
  /// Number of spectrometer we have.
  //-----------------------------------------------------------------------

  int number_spectrometer() const override
  {
    return stokes_coef->stokes_coefficient().rows();
  }
  Spectrum reflectance(const SpectralDomain& Spec_domain, int Spec_index,
                       bool Skip_jacobian = false) const override;
  void print(std::ostream& Os,
             [[maybe_unused]] bool Short_form = false) const override
  {
    Os << *stokes_coef;
  }

  /// Required observable functions
  void add_observer(
      Observer<std::vector<boost::shared_ptr<NamedSpectrum>>>& Obs) override
  {
    add_observer_do(Obs);
  }
  void remove_observer(
      Observer<std::vector<boost::shared_ptr<NamedSpectrum>>>& Obs) override
  {
    remove_observer_do(Obs);
  }

  std::vector<boost::shared_ptr<GenericObject>> subobject_list() const override
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    res.emplace_back(stokes_coef);
    return res;
  }

protected:
  //-----------------------------------------------------------------------
  /// Constructor.
  /// \param Stokes_coef The stokes coefficients to go from vector stokes
  /// parameters to reflectance.
  //-----------------------------------------------------------------------

  explicit RadiativeTransferFixedStokesCoefficient(
      const boost::shared_ptr<StokesCoefficient>& Stokes_coef)
    : stokes_coef(Stokes_coef)
  {
  }

  //-----------------------------------------------------------------------
  /// Default constructor, derived classes should set up stokes_coef.
  //-----------------------------------------------------------------------

  RadiativeTransferFixedStokesCoefficient() = default;

  /// Object to go from stokes vector to reflectance.
  boost::shared_ptr<StokesCoefficient> stokes_coef;
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(RadiativeTransferFixedStokesCoefficient);
#endif
