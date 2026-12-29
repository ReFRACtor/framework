#pragma once

#include <string>
#include <boost/shared_ptr.hpp>

#include "spectrum_effect_imp_base.h"
#include "state_mapping.h"

namespace FullPhysics {
/****************************************************************/ /**
 Corrects Spectrum spectral domain to account for the doppler shift
 due to the relative velocity between earth and the instrument.
 This value is retrievable due to the way the class is structured.
*******************************************************************/
class InstrumentDoppler : virtual public SpectrumEffectImpBase {
public:
  //-----------------------------------------------------------------------
  /// Constructor. The velocity can be given in any unit of velocity, the
  /// coefficient (and the state vector element) is in m / s.
  //-----------------------------------------------------------------------

  explicit InstrumentDoppler(const DoubleWithUnit& Relative_velocity,
                             boost::shared_ptr<StateMapping> Mapping =
                                 boost::make_shared<StateMappingLinear>());
  InstrumentDoppler(const double Relative_velocity_value,
                    const std::string& Relative_velocity_units,
                    boost::shared_ptr<StateMapping> Mapping =
                        boost::make_shared<StateMappingLinear>());

  void apply_effect(
      Spectrum& Spec,
      const ForwardModelSpectralGrid& Forward_model_grid) const override;

  std::string sub_state_identifier() const override
  {
    return "instrument_doppler";
  }

  std::string state_vector_name_i(int i) const override
  {
    return "Instrument Doppler Correction " + std::to_string(i + 1);
  }
  void print(std::ostream& Os, bool Short_form = false) const override;

  std::string name() const override { return "instrument_doppler"; }

private:
  Unit vel_units;
  InstrumentDoppler() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(InstrumentDoppler);
