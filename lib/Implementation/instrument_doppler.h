#ifndef INSTRUMENT_DOPPLER_H
#define INSTRUMENT_DOPPLER_H

#include <boost/lexical_cast.hpp>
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
    return "Instrument Doppler Correction " +
           boost::lexical_cast<std::string>(i + 1);
  }
  void print(std::ostream& Os, bool Short_form = false) const override;

  std::string name() const override { return "instrument_doppler"; }

private:
  Unit vel_units;
  InstrumentDoppler() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(InstrumentDoppler);
#endif
