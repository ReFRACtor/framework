#pragma once
#include "level_1b.h"
#include <boost/shared_ptr.hpp>
#include <vector>

namespace FullPhysics {
/****************************************************************/ /**
  Scales the measured radiance of another Level1b class for each
  spectral band.
*******************************************************************/

class Level1bScaleRadiance : public Level1b {
public:
  Level1bScaleRadiance(const boost::shared_ptr<Level1b>& L1b,
                       const blitz::Array<double, 1>& Scaling)
    : l1b(L1b), scaling(Scaling)
  {
  }

  int number_spectrometer() const override
  {
    return l1b->number_spectrometer();
  }

  DoubleWithUnit relative_velocity(int Sensor_index) const override
  {
    return l1b->relative_velocity(Sensor_index);
  }

  Time time(int Sensor_index) const override { return l1b->time(Sensor_index); }

  DoubleWithUnit latitude(int i) const override { return l1b->latitude(i); }

  DoubleWithUnit longitude(int i) const override { return l1b->longitude(i); }

  DoubleWithUnit sounding_zenith(int i) const override
  {
    return l1b->sounding_zenith(i);
  }

  DoubleWithUnit sounding_azimuth(int i) const override
  {
    return l1b->sounding_azimuth(i);
  }

  blitz::Array<double, 1> stokes_coefficient(int i) const override
  {
    return l1b->stokes_coefficient(i);
  }

  DoubleWithUnit solar_zenith(int i) const override
  {
    return l1b->solar_zenith(i);
  }

  DoubleWithUnit solar_azimuth(int i) const override
  {
    return l1b->solar_azimuth(i);
  }

  DoubleWithUnit altitude(int i) const override { return l1b->altitude(i); }

  SpectralDomain sample_grid(int Sensor_index) const override
  {
    return l1b->sample_grid(Sensor_index);
  }

  SpectralRange radiance(int Sensor_index) const override;

  void print(std::ostream& Os) const override;
private:
  boost::shared_ptr<Level1b> l1b;
  blitz::Array<double, 1> scaling;
  Level1bScaleRadiance() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(Level1bScaleRadiance);
