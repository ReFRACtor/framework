#ifndef APPLY_INSTRUMENT_UNITS_H
#define APPLY_INSTRUMENT_UNITS_H

#include "instrument_correction.h"

namespace FullPhysics {

/****************************************************************/ /**
 An InstrumentCorrection class that applies units and scales 
 monochromatic radiances in those cases  when no other modifications 
 applies radiances.

 Useful for instance when doing thermal only calculations with no
 solar model which would normally apply units to the spectra.
*******************************************************************/

class ApplyInstrumentUnits : virtual public InstrumentCorrection,
                             public Printable<ApplyInstrumentUnits> {

public:
  explicit ApplyInstrumentUnits(const Unit& units,
                                const double scale_factor = 1.0)
    : spectral_units(units), scaling(scale_factor) {};

  void apply_correction(const SpectralDomain& Pixel_grid,
                        const std::vector<int>& Pixel_list,
                        SpectralRange& Radiance) const override;

  void print(std::ostream& Os) const override;

private:
  Unit spectral_units;
  double scaling;
  ApplyInstrumentUnits() : scaling(1.0) {}
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(ApplyInstrumentUnits);

#endif
