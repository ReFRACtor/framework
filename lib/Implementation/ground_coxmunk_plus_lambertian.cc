#include "ground_coxmunk_plus_lambertian.h"
#include "fp_serialize_support.h"
#include "ostream_pad.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void GroundCoxmunkPlusLambertian::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(Ground) & FP_BASE_OBJECT_NVP(SubStateVectorProxy) &
      FP_NVP_(coxmunk) & FP_NVP_(lambertian);
}

FP_IMPLEMENT(GroundCoxmunkPlusLambertian);

#ifdef HAVE_LUA
#include "register_lua.h"

boost::shared_ptr<Ground>
ground_cm_plus_lamb_output_create(boost::shared_ptr<Ground>& coxmunk,
                                  boost::shared_ptr<Ground>& lambertian)
{
  return boost::shared_ptr<GroundCoxmunkPlusLambertian>(
      new GroundCoxmunkPlusLambertian(
          boost::dynamic_pointer_cast<GroundCoxmunk>(coxmunk),
          boost::dynamic_pointer_cast<GroundLambertian>(lambertian)));
}

// clang-format off
REGISTER_LUA_DERIVED_CLASS(GroundCoxmunkPlusLambertian, Ground)
.def(luabind::constructor<boost::shared_ptr<GroundCoxmunk>&, boost::shared_ptr<GroundLambertian>&>())
.scope
[
    luabind::def("create", &ground_cm_plus_lamb_output_create)
]
REGISTER_LUA_END()
// clang-format on
#endif

GroundCoxmunkPlusLambertian::GroundCoxmunkPlusLambertian(
    const boost::shared_ptr<GroundCoxmunk>& Coxmunk,
    const boost::shared_ptr<GroundLambertian>& Lambertian)
  : coxmunk_(Coxmunk), lambertian_(Lambertian)
{
  std::vector<boost::shared_ptr<SubStateVectorObserver>> proxied;
  proxied.emplace_back(coxmunk_);
  proxied.emplace_back(lambertian_);
  initialize(proxied);
}

//-----------------------------------------------------------------------
/// The proxied grounds tell their own observers of the change, and we
/// tell ours.
//-----------------------------------------------------------------------

void GroundCoxmunkPlusLambertian::update_sub_state(
    const ArrayAd<double, 1>& Sv_sub, const blitz::Array<double, 2>& Cov_sub)
{
  SubStateVectorProxy::update_sub_state(Sv_sub, Cov_sub);
  Observable<Ground>::notify_update_do(*this);
}

ArrayAd<double, 1>
GroundCoxmunkPlusLambertian::surface_parameter(const double wn,
                                               const int sensor_index) const
{
  ArrayAd<double, 1> spars = coxmunk_->surface_parameter(wn, sensor_index);
  AutoDerivative<double> lamb_param =
      lambertian_->surface_parameter(wn, sensor_index)(0);
  // The Cox-Munk part has no derivatives if the windspeed isn't retrieved
  if(spars.is_constant() && !lamb_param.is_constant())
    spars.resize_number_variable(lamb_param.number_variable());
  spars(2) = lamb_param;
  return spars;
}

void GroundCoxmunkPlusLambertian::print(std::ostream& Os) const
{
  OstreamPad opad(Os, "    ");
  Os << "GroundCoxmunkPlusLambertian:\n";
  coxmunk_->print(opad);
  lambertian_->print(opad);
  opad.strict_sync();
}
