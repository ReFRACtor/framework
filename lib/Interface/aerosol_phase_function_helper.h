#pragma once

#include "aerosol.h"
#include "array_ad.h"
#include "double_with_unit.h"
#include "printable.h"

namespace FullPhysics {

/****************************************************************/ /**
  Helper class to return aerosol phase functions. Due to the 
  computational expense of computing these values it is a good idea
  to delay computation until the number of moments and scattering
  matrix elements is known. These classes provide wrappers for 
  encapsulating those calls.
 *******************************************************************/

class AerosolPhaseFunctionHelper
  : public Printable<AerosolPhaseFunctionHelper> {
public:
  AerosolPhaseFunctionHelper() = default;
  virtual const std::vector<ArrayAd<double, 3>>
  phase_function_moments_per_particle(int num_moments = -1,
                                      int num_scattering = -1) const = 0;
  //-----------------------------------------------------------------------
  /// Print description of object.
  //-----------------------------------------------------------------------

  virtual void print(std::ostream& Os) const
  {
    Os << "AerosolPhaseFunctionHelper";
  }
private:
  FP_SERIALIZABLE();
};

/****************************************************************/ /**
  Pass through passed aerosol moments, in this case the number of
  moments and scattering are trimmed from the inputs
*******************************************************************/

class AerosolPhaseFunctionPassThruHelper : public AerosolPhaseFunctionHelper {
public:
  explicit AerosolPhaseFunctionPassThruHelper(
      const std::vector<ArrayAd<double, 3>>& aerosol_pf_moments);
  const std::vector<ArrayAd<double, 3>>
  phase_function_moments_per_particle(int num_moments = -1,
                                      int num_scattering = -1) const override;
  void print(std::ostream& Os) const override
  {
    Os << "AerosolPhaseFunctionPassThruHelper";
  }
private:
  std::vector<ArrayAd<double, 3>> aerosol_pf_moments_in;
  AerosolPhaseFunctionPassThruHelper() = default;
  FP_SERIALIZABLE();
};

/****************************************************************/ /**
  Compute aerosol phase functions using the Aerosol class hiearchy
*******************************************************************/

class AerosolPhaseFunctionComputeHelper : public AerosolPhaseFunctionHelper {
public:
  AerosolPhaseFunctionComputeHelper(const DoubleWithUnit spectral_point,
                                    const boost::shared_ptr<Aerosol>& aerosol);
  const std::vector<ArrayAd<double, 3>>
  phase_function_moments_per_particle(int num_moments = -1,
                                      int num_scattering = -1) const override;
  void print(std::ostream& Os) const override
  {
    Os << "AerosolPhaseFunctionComputeHelper";
  }
private:
  double wn = 0.0;
  boost::shared_ptr<Aerosol> aerosol_;
  AerosolPhaseFunctionComputeHelper() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(AerosolPhaseFunctionHelper);
FP_EXPORT_KEY(AerosolPhaseFunctionPassThruHelper);
FP_EXPORT_KEY(AerosolPhaseFunctionComputeHelper);
