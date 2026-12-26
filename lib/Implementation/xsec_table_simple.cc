#include "xsec_table_simple.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void XSecTableSimple::serialize(Archive& ar,
                                [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(XSecTableImpBase);
}

FP_IMPLEMENT(XSecTableSimple);

XSecTableSimple::XSecTableSimple(const ArrayWithUnit<double, 1>& Spectral_grid,
                                 const ArrayWithUnit<double, 2>& XSec_values,
                                 double Conversion_factor)
  : XSecTableImpBase(Spectral_grid, XSec_values, Conversion_factor)
{
}

ArrayAdWithUnit<double, 1> XSecTableSimple::optical_depth_each_layer_unweighted(
    DoubleWithUnit spectral_point,
    ArrayAdWithUnit<double, 1> gas_density_levels,
    [[maybe_unused]] ArrayAdWithUnit<double, 1> temperature_levels) const
{
  DoubleWithUnit xsec_value = cross_section_value(spectral_point);
  ArrayAd<double, 1> gas_od(gas_density_levels.rows() - 1,
                            gas_density_levels.number_variable());

  for(int lay_idx = 0; lay_idx < gas_od.rows(); lay_idx++) {
    gas_od(lay_idx) =
        (gas_density_levels.value(lay_idx) * xsec_value.value +
         gas_density_levels.value(lay_idx + 1) * xsec_value.value) *
        0.5;
  }

  return ArrayAdWithUnit<double, 1>(gas_od, gas_density_levels.units *
                                                xsec_value.units);
}
