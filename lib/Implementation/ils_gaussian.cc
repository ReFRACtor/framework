#include "ils_gaussian.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void IlsGaussian::serialize(Archive& ar, const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(IlsFunction) & FP_NVP(gamma) &
      FP_NVP_(band_name);
  if(version < 1) {
    // Written by 1.x, nothing used it
    std::string hdf_band_name_;
    ar& FP_NVP_(hdf_band_name);
  }
}

FP_IMPLEMENT(IlsGaussian);

void IlsGaussian::ils(const AutoDerivative<double>& wn_center,
                      const blitz::Array<double, 1>& wn,
                      ArrayAd<double, 1>& res_a) const
{
  const double sqrt_PI = 1.7724538509055159;
  Array<AutoDerivative<double>, 1> res(wn.shape());
  res = exp(-sqr((wn - wn_center) / gamma)) / (gamma * sqrt_PI);
  res_a.reference(ArrayAd<double, 1>(res));
}
