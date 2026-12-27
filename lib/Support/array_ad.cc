#include "array_ad.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class T, int D>
template<class Archive>
void ArrayAd<T, D>::serialize(Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  register_serialized_base<ArrayAd<T, D>, GenericObject>();
  ar& FP_NVP(val) & FP_NVP(jac) & FP_NVP(is_const);
}

FP_IMPLEMENT(ArrayAd_double_1);
FP_IMPLEMENT(ArrayAd_double_2);
FP_IMPLEMENT(ArrayAd_double_3);
FP_IMPLEMENT(ArrayAd_double_4);
