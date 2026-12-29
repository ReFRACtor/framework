#pragma once
#include "aerosol_property_imp_base.h"
#include "hdf_file.h"
#include "linear_interpolate.h"
#include "scattering_moment_interpolator.h"
#include "relative_humidity.h"
#include <boost/shared_ptr.hpp>

namespace FullPhysics {
/****************************************************************/ /**
  This gives the Aerosol properties for an Aerosol. This particular
  implementation reads the Aerosol properties from the HDF group in
  a HDF file. The fields "wave_number", "extinction_coefficient",
  "scattering_coefficient" and "phase_function_moment" are read.

  The HDF file supplies the particle properties for a few
  wavenumbers. We then linearly interpolate to get the aerosol
  properties for wavenumbers between these value.  If a wavenumber
  outside the range of the file is requested, then we extrapolate to
  get the value.

  This variation of AerosolProperty interpolates the aerosol
  properties by the relative humidity. The derivative with respect to
  the relative humidity (so to the water vapor, temperature and
  pressure) is left out on purpose, the properties are constants for the
  Jacobian: the intermediate variables of the RT have no place for it.
*******************************************************************/
class AerosolPropertyRhHdf : public AerosolPropertyImpBase {
public:
  AerosolPropertyRhHdf(const HdfFile& F, const std::string& Group_name,
                       const boost::shared_ptr<Pressure>& Press,
                       const boost::shared_ptr<RelativeHumidity>& Rh);
  ArrayAd<double, 1>
  extinction_coefficient_each_layer(double wn) const override;
  ArrayAd<double, 1>
  scattering_coefficient_each_layer(double wn) const override;
  ArrayAd<double, 3>
  phase_function_moment_each_layer(double wn, int nmom = -1,
                                   int nscatt = -1) const override;
  void print(std::ostream& Os) const override;
private:
  boost::shared_ptr<Pressure> press;
  boost::shared_ptr<RelativeHumidity> rh;
  std::vector<double> rh_val;
  std::vector<boost::shared_ptr<LinearInterpolate<double, double>>> qext;
  std::vector<boost::shared_ptr<LinearInterpolate<double, double>>> qscat;
  std::vector<boost::shared_ptr<ScatteringMomentInterpolate>> pf;
  std::string hdf_file, hdf_group;
  AerosolPropertyRhHdf() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(AerosolPropertyRhHdf);
FP_CLASS_VERSION(AerosolPropertyRhHdf, 1);
