#pragma once
#include "solar_absorption_spectrum.h"
#include "hdf_file.h"
#include "linear_interpolate.h"
#include "solar_table_range.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class calculates the solar absorption spectrum.

  This particular implementation reads a table of values, and
  interpolates to give a value.

  A point outside of the table is an error, see SolarTableRange.
*******************************************************************/

class SolarAbsorptionTable : public SolarAbsorptionSpectrum {
public:
  SolarAbsorptionTable(const HdfFile& Hdf_static_input,
                       const std::string& Hdf_group);
  void print(std::ostream& Os) const override;
  Spectrum
  solar_absorption_spectrum(const SpectralDomain& spec_domain) const override;
private:
  Unit domain_unit;
  LinearInterpolate<double, double> table;
  SolarTableRange table_range;
  std::string hdf_file_name;
  std::string hdf_group;
  void init(const HdfFile& F, const std::string& Hdf_group);
  SolarAbsorptionTable() = default;
  FP_SERIALIZABLE_WITH_SPLIT();
};
}

FP_EXPORT_KEY(SolarAbsorptionTable);
