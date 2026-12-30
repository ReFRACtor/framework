%include "fp_common.i"
%{
#include "ils_instrument.h"
#include "sub_state_vector_array.h"
%}
%base_import(instrument)
%import "instrument_correction.i"
%import "ils.i"
%import "instrument_correction.i"
%import "spectrum.i"
%import "state_vector.i"
%fp_shared_ptr(FullPhysics::IlsInstrument);

namespace FullPhysics {

%feature("notabstract") IlsInstrument;

class IlsInstrument : public Instrument {
public:
  IlsInstrument(const std::vector<boost::shared_ptr<Ils> >& Ils_list,
		const std::vector<std::vector<boost::shared_ptr<InstrumentCorrection> > >&
		Instrument_correction = 
		std::vector<std::vector<boost::shared_ptr<InstrumentCorrection> > >());
  virtual Spectrum apply_instrument_model(
    const Spectrum& High_resolution_spectrum,
    const std::vector<int>& Pixel_list,
    int Sensor_index, bool Skip_jacobian = false) const;
  virtual void notify_update(const Ils& D);
  virtual void notify_update(const InstrumentCorrection& C);
  boost::shared_ptr<Ils> ils(int Sensor_index) const;
  const std::vector<boost::shared_ptr<InstrumentCorrection> >&
  instrument_correction(int Sensor_index) const;
  %python_attribute(subobject_list, std::vector<boost::shared_ptr<GenericObject> >);
  %pickle_serialization();
};
}
