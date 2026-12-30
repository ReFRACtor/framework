#pragma once
#include "radiative_transfer.h"
#include "observer.h"
#include "named_spectrum.h"
#include "stokes_coefficient.h"

namespace FullPhysics {
/****************************************************************/ /**
  For GOSAT and OCO, we have a set of stokes coefficients to go from
  Stokes vector to radiation. This class captures that common behavior.

  We support both vector and scalar calculations. Because of the large
  size of the arrays returned, we often use only a subset of the
  stokes parameters given by number_stokes(). This can be up to 4, in
  which case we return I, Q, U and V (in that order). For Gosat, we
  commonly return 3 parameters: I, Q and U.

  If the Radiative Transfer code is scalar, then you can either set
  the number_stokes() to 1 and return I, or just set the terms other
  than I to 0.
*******************************************************************/

class RadiativeTransferFixedStokesCoefficient
  : public RadiativeTransfer,
    public Observable<std::vector<boost::shared_ptr<NamedSpectrum>>> {
public:
  //-----------------------------------------------------------------------
  /// Stokes coefficients used to go from Stokes vector to scalar
  /// reflectance.
  //-----------------------------------------------------------------------

  const boost::shared_ptr<StokesCoefficient>& stokes_coefficient() const
  {
    return stokes_coef;
  }

  //-----------------------------------------------------------------------
  /// Number of stokes parameters we will return in stokes and
  /// stokes_and_jacobian.
  //-----------------------------------------------------------------------

  virtual int number_stokes() const = 0;

  //-----------------------------------------------------------------------
  /// Number of spectrometer we have.
  //-----------------------------------------------------------------------

  virtual int number_spectrometer() const
  {
    return stokes_coef->stokes_coefficient().rows();
  }

  //-----------------------------------------------------------------------
  /// Calculate stokes vector for the given set of wavenumbers/wavelengths.
  ///
  /// \param Spec_domain List of wavenumber/wavelength to calculate for.
  /// \param Sensor_index The Spectral index
  /// \return The set of stokes coefficients. This is
  ///      Spec_domain.data().rows() x number_stokes() in size.
  //-----------------------------------------------------------------------

  virtual blitz::Array<double, 2> stokes(const SpectralDomain& Spec_domain,
                                         int Sensor_index) const = 0;

  //-----------------------------------------------------------------------
  /// Calculate stokes vector for the given set of
  /// wavenumbers/wavelengths. This also calculates the Jacobian of the
  /// stokes with respect to the state vector elements.
  ///
  /// \param Spec_domain List of wavenumber/wavelength to calculate for.
  /// \param Sensor_index The Spectral index
  /// \return The set of stokes coefficients, along with derivatives with
  ///   respect to the state vector elements. This is
  ///   Spec_domain.data().rows() x number_stokes() in size.
  //-----------------------------------------------------------------------

  virtual ArrayAd<double, 2>
  stokes_and_jacobian(const SpectralDomain& Spec_domain,
                      int Sensor_index) const = 0;

  //-----------------------------------------------------------------------
  /// Units of the Stokes vector and of what reflectance returns. This is
  /// sr^-1, the radiance for a solar irradiance of 1, or W / m^2 / sr /
  /// cm^-1 when the only source is thermal emission.
  ///
  /// With both sources the two are added as they are and the units are
  /// sr^-1. The sum means something only if the solar irradiance is 1 in
  /// the units of the thermal emission, so calculate the two separately and
  /// add them after the solar model.
  //-----------------------------------------------------------------------

  virtual Unit reflectance_units() const { return units::inv_sr; }

  Spectrum reflectance(const SpectralDomain& Spec_domain, int Sensor_index,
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
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(RadiativeTransferFixedStokesCoefficient);
