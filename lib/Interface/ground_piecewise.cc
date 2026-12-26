#include "ground_piecewise.h"
#include "fp_serialize_support.h"
#include "fp_exception.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void GroundPiecewise::serialize(Archive& ar, const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(GroundImpBase) &
      FP_NVP_(spectral_points);
  // ground_interp isn't saved, load() recreates it.
  boost::serialization::split_member(ar, *this, version);
}

template<class Archive>
void GroundPiecewise::save([[maybe_unused]] Archive& ar,
                           [[maybe_unused]] const unsigned int version) const
{
  // Nothing more to do
}
template<class Archive>
void GroundPiecewise::load([[maybe_unused]] Archive& ar,
                           [[maybe_unused]] const unsigned int version)
{
  // This updates ground_interp.
  update_sub_state_hook();
}

FP_IMPLEMENT(GroundPiecewise);

GroundPiecewise::GroundPiecewise(
    const ArrayWithUnit<double, 1>& spectral_points,
    const blitz::Array<double, 1>& point_values,
    const boost::shared_ptr<StateMapping>& Mapping)
{
  spectral_points_ = spectral_points;
  init(point_values, Mapping);
  update_sub_state_hook();
}

const ArrayWithUnit<double, 1>& GroundPiecewise::spectral_points() const
{
  return spectral_points_;
}

/// Compute surface parameter array used by radiative transfer
ArrayAd<double, 1>
GroundPiecewise::surface_parameter(const double wn,
                                   [[maybe_unused]] const int spec_index) const
{
  AutoDerivative<double> wn_value =
      value_at_point(DoubleWithUnit(wn, units::inv_cm));
  ArrayAd<double, 1> spars(1, wn_value.number_variable());
  spars(0) = wn_value;
  return spars;
}

/// Return value by querying with an spectral point in arbitrary units
const AutoDerivative<double>
GroundPiecewise::value_at_point(const DoubleWithUnit wave_point) const
{
  double point_val = wave_point.convert_wave(spectral_points_.units).value;
  return (*ground_interp)(point_val);
}

void GroundPiecewise::update_sub_state_hook()
{
  // The spectral points pair with the mapped coefficients, which a
  // mapping (StateMappingAtIndexes, a basis matrix) may make a different
  // size from the retrieved ones.
  ArrayAd<double, 1> mapped_state_coeff = mapping->mapped_state(coeff);
  if(mapped_state_coeff.rows() != spectral_points_.rows()) {
    Exception e;
    e << "GroundPiecewise has " << spectral_points_.rows()
      << " spectral points but the mapping gives " << mapped_state_coeff.rows()
      << " values";
    throw e;
  }

  std::vector<AutoDerivative<double>> points_list;
  std::vector<AutoDerivative<double>> coeff_list;
  for(int idx = 0; idx < mapped_state_coeff.rows(); idx++) {
    points_list.emplace_back(spectral_points_.value(idx));
    coeff_list.emplace_back(mapped_state_coeff(idx));
  }

  using interp_type =
      LinearInterpolate<AutoDerivative<double>, AutoDerivative<double>>;
  ground_interp.reset(new interp_type(points_list.begin(), points_list.end(),
                                      coeff_list.begin()));
}
