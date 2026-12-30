#pragma once
#include "instrument.h"
#include "ils.h"
#include "instrument_correction.h"
#include <vector>

namespace FullPhysics {

/****************************************************************/ /**
  This is a instrument that uses a Ils object for each spectrometer
  to model the instrument.
*******************************************************************/

class IlsInstrument : virtual public Instrument,
                      public Observer<Ils>,
                      public Observer<InstrumentCorrection> {
public:
  explicit IlsInstrument(
      const std::vector<boost::shared_ptr<Ils>>& Ils_list,
      const std::vector<std::vector<boost::shared_ptr<InstrumentCorrection>>>&
          Instrument_correction = std::vector<
              std::vector<boost::shared_ptr<InstrumentCorrection>>>());
  int number_spectrometer() const override
  {
    return static_cast<int>(ils_.size());
  }
  Spectrum apply_instrument_model(const Spectrum& High_resolution_spectrum,
                                  const std::vector<int>& Pixel_list,
                                  int Sensor_index,
                                  bool Skip_jacobian = false) const override;
  SpectralDomain pixel_spectral_domain(int Sensor_index) const override
  {
    range_check(Sensor_index, 0, number_spectrometer());
    return ils_[static_cast<std::size_t>(Sensor_index)]->pixel_grid();
  }
  DoubleWithUnit high_res_extension(int Sensor_index) const override
  {
    range_check(Sensor_index, 0, number_spectrometer());
    return ils_[static_cast<std::size_t>(Sensor_index)]->high_res_extension();
  }
  void print(std::ostream& Os) const override;
  void notify_update([[maybe_unused]] const Ils& D) override
  {
    notify_update_do(*this);
  }
  void notify_update([[maybe_unused]] const InstrumentCorrection& C) override
  {
    notify_update_do(*this);
  }

  //-----------------------------------------------------------------------
  /// Underlying Ils.
  //-----------------------------------------------------------------------
  boost::shared_ptr<Ils> ils(int Sensor_index) const
  {
    range_check(Sensor_index, 0, number_spectrometer());
    return ils_[static_cast<std::size_t>(Sensor_index)];
  }

  //-----------------------------------------------------------------------
  /// Underlying InstrumentCorrection.
  //-----------------------------------------------------------------------
  const std::vector<boost::shared_ptr<InstrumentCorrection>>&
  instrument_correction(int Sensor_index) const
  {
    range_check(Sensor_index, 0, number_spectrometer());
    return inst_corr[static_cast<std::size_t>(Sensor_index)];
  }
  virtual std::vector<boost::shared_ptr<GenericObject>> subobject_list() const;
private:
  std::vector<boost::shared_ptr<Ils>> ils_;
  std::vector<std::vector<boost::shared_ptr<InstrumentCorrection>>> inst_corr;
  IlsInstrument() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(IlsInstrument);
