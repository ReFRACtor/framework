#ifndef RADIANCE_SCALING_MUSES_FITTED_H
#define RADIANCE_SCALING_MUSES_FITTED_H
#include "radiance_scaling.h"
#include "double_with_unit.h"
#include "instrument_correction.h"
#include "sub_state_vector_array.h"

namespace FullPhysics {

/****************************************************************/ /**
  This is a variation of RadianceScalingSvFit. This is essentially
  the same thing, but MUSES uses a different formulation of the
  polynomial. We could cram this into RadianceScalingSvFit by
  manipulating the state vector, but it is cleaner just to have a
  stand alone class.
*******************************************************************/

class RadianceScalingSvMusesFit
  : public RadianceScaling,
    public SubStateVectorArray<InstrumentCorrection> {
public:
  //-----------------------------------------------------------------------
  /// Constructor.
  ///
  /// \param Coeff - Initial value of scale factor
  /// \param Band_ref - The wavenumber/wavelength that the scaling
  ///    coefficients are relative to.
  /// \param Band_name - Name of band
  //-----------------------------------------------------------------------

  RadianceScalingSvMusesFit(const blitz::Array<double, 1>& Coeff,
                            const DoubleWithUnit& Band_ref,
                            const std::string& Band_name)
  {
    RadianceScaling::init(Coeff, Band_ref, Band_name);
    SubStateVectorArray<InstrumentCorrection>::init(Coeff);
  }

  ~RadianceScalingSvMusesFit() override = default;

  std::string sub_state_identifier() const override
  {
    return "radiance_scaling_sv_muses_fit";
  }

  std::string state_vector_name_i(int i) const override;

  void apply_correction(const SpectralDomain& Pixel_grid,
                        const std::vector<int>& Pixel_list,
                        SpectralRange& Radiance) const override;
  void apply_scaling(const SpectralDomain& Grid,
                     SpectralRange& Radiance) const override;

  void print(std::ostream& Os) const override;

  void notify_update(const StateVector& Sv) override
  {
    // Call base notify to handle SV stuff
    SubStateVectorObserver::notify_update(Sv);

    // Then set scaling_coeff to reference true coeff array, which is an ArrayAd
    scaling_coeff.reference(coeff);
  };

  //-----------------------------------------------------------------------
  /// Assumed uncertainty of radiance scaling coefficients
  //-----------------------------------------------------------------------

  blitz::Array<double, 1> radiance_scaling_coeff_uncertainty() const override
  {
    blitz::Array<double, 1> res(sv_cov_sub.rows());
    if(res.rows() <= 0) {
      res.resize(1);
      res = 0;
    }
    for(int idx = 0; idx < sv_cov_sub.rows(); idx++) {
      double cov_val = sv_cov_sub(idx, idx);
      res(idx) = (cov_val < 0 ? 0 : sqrt(cov_val));
    }
    return res;
  }
private:
  RadianceScalingSvMusesFit() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(RadianceScalingSvMusesFit);
#endif
