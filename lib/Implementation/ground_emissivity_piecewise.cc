#include "ground_emissivity_piecewise.h"
#include "fp_serialize_support.h"
#include "ostream_pad.h"
#include <format>

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void GroundEmissivityPiecewise::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(GroundPiecewise);
}

FP_IMPLEMENT(GroundEmissivityPiecewise);

GroundEmissivityPiecewise::GroundEmissivityPiecewise(
    const ArrayWithUnit<double, 1>& spectral_points,
    const blitz::Array<double, 1>& emissivity_values,
    const boost::shared_ptr<StateMapping>& Mapping)
  : GroundPiecewise(spectral_points, emissivity_values, Mapping)
{
}

std::string GroundEmissivityPiecewise::sub_state_identifier() const
{
  return "ground/emissivity_piecewise";
}

std::string GroundEmissivityPiecewise::state_vector_name_i(int i) const
{
  range_check(i, 0, spectral_points_.rows());
  return "Ground Emissivity Piecewise at " +
         std::format("{:.17g}", spectral_points_.value(i)) + " " +
         spectral_points_.units.name();
}

void GroundEmissivityPiecewise::print(std::ostream& Os) const
{
  OstreamPad opad(Os, "    ");
  Os << "GroundEmissivityPiecewise:" << '\n';

  Array<double, 1> point_vals = spectral_points_.value;
  opad << point_vals.rows() << " emissivity coefficients (" << point_vals(0)
       << "-" << point_vals(point_vals.rows() - 1) << " "
       << spectral_points_.units.name() << ")" << '\n';

  opad.strict_sync();
}
