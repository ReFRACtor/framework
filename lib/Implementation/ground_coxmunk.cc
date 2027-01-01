#include "ground_coxmunk.h"
#include "fp_serialize_support.h"
#include "polynomial_eval.h"
#include "ostream_pad.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void GroundCoxmunk::serialize(Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(GroundImpBase) & FP_NVP_(refractive_index);
}

FP_IMPLEMENT(GroundCoxmunk);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(GroundCoxmunk, Ground)
.def(luabind::constructor<const double,
                          const blitz::Array<double, 1>&>())
REGISTER_LUA_END()
// clang-format on
#endif

GroundCoxmunk::GroundCoxmunk(double Windspeed,
                             const blitz::Array<double, 1>& Refr_index,
                             boost::shared_ptr<StateMapping> Mapping)
  : refractive_index_(Refr_index)
{
  SubStateVectorArray<Ground>::init(Windspeed, Mapping);
}

ArrayAd<double, 1> GroundCoxmunk::surface_parameter([[maybe_unused]] double wn,
                                                    int sensor_index) const
{
  ArrayAd<double, 1> spars;
  spars.resize(4, windspeed().number_variable());
  spars(0) = windspeed();
  spars(1) = refractive_index(sensor_index);
  spars(2) = 0;
  // 0 = no shadowing, 1 = include shadowing
  spars(3) = 0;
  return spars;
}

const AutoDerivative<double> GroundCoxmunk::windspeed() const
{
  return mapped_state()(0);
}

double GroundCoxmunk::refractive_index(const int Spec_idx) const
{
  range_check(Spec_idx, 0, refractive_index_.rows());
  return refractive_index_(Spec_idx);
}

std::string GroundCoxmunk::state_vector_name_i([[maybe_unused]] int i) const
{
  return "Ground Coxmunk Windspeed";
}

void GroundCoxmunk::print(std::ostream& Os) const
{
  OstreamPad opad(Os, "    ");
  Os << "GroundCoxmunk:\n";
  opad << "Windspeed: " << windspeed().value() << '\n'
       << "Refractive Index: " << refractive_index_ << '\n';
  opad.strict_sync();
}

void GroundCoxmunk::update_sub_state_hook()
{
  // Check that windspeed isn't negative.
  if(windspeed().value() < 0) {
    Exception err;
    err << "Windspeed has gone negative: " << windspeed().value();
    throw err;
  }
}
