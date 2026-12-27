#include "aerosol_property_hdf.h"
#include "ostream_pad.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void AerosolPropertyHdf::serialize(Archive& ar,
                                   [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(AerosolPropertyImpBase) &
      FP_NVP(press) & FP_NVP(qext) & FP_NVP(qscat) & FP_NVP(pf) &
      FP_NVP(hdf_file) & FP_NVP(hdf_group);
}

FP_IMPLEMENT(AerosolPropertyHdf);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(AerosolPropertyHdf, AerosolProperty)
.def(luabind::constructor<const HdfFile&, const std::string&, 
     const boost::shared_ptr<Pressure>&>())
REGISTER_LUA_END()
// clang-format on
#endif

//-----------------------------------------------------------------------
/// Read the given group in the given file for the aerosol properties.
//-----------------------------------------------------------------------

AerosolPropertyHdf::AerosolPropertyHdf(const HdfFile& F,
                                       const std::string& Group_name,
                                       const boost::shared_ptr<Pressure>& Press)
  : hdf_file(F.file_name()), hdf_group(Group_name)
{
  press = Press;
  Array<double, 1> wn(F.read_field<double, 1>(Group_name + "/wave_number"));
  Array<double, 1> qscatv(
      F.read_field<double, 1>(Group_name + "/scattering_coefficient"));
  Array<double, 1> qextv(
      F.read_field<double, 1>(Group_name + "/extinction_coefficient"));
  Array<double, 3> pfv(
      F.read_field<double, 3>(Group_name + "/phase_function_moment"));
  qext.reset(new LinearInterpolate<double, double>(wn.begin(), wn.end(),
                                                   qextv.begin()));
  qscat.reset(new LinearInterpolate<double, double>(wn.begin(), wn.end(),
                                                    qscatv.begin()));
  std::vector<Array<double, 2>> pf_vec;
  pf_vec.reserve(static_cast<std::size_t>(pfv.rows()));
  for(int i = 0; i < pfv.rows(); ++i)
    pf_vec.push_back(Array<double, 2>(pfv(i, Range::all(), Range::all())));
  pf.reset(
      new ScatteringMomentInterpolate(wn.begin(), wn.end(), pf_vec.begin()));
}

ArrayAd<double, 1>
AerosolPropertyHdf::extinction_coefficient_each_layer(double wn) const
{
  firstIndex i1;
  secondIndex i2;
  AutoDerivative<double> t = (*qext)(wn);
  ArrayAd<double, 1> res(press->number_layer(), t.number_variable());
  res.value() = t.value();
  if(t.number_variable() > 0)
    res.jacobian() = t.gradient()(i2);
  return res;
}

ArrayAd<double, 1>
AerosolPropertyHdf::scattering_coefficient_each_layer(double wn) const
{
  firstIndex i1;
  secondIndex i2;
  AutoDerivative<double> t = (*qscat)(wn);
  ArrayAd<double, 1> res(press->number_layer(), t.number_variable());
  res.value() = t.value();
  if(t.number_variable() > 0)
    res.jacobian() = t.gradient()(i2);
  return res;
}

ArrayAd<double, 3>
AerosolPropertyHdf::phase_function_moment_each_layer(double wn, int nmom,
                                                     int nscatt) const
{
  firstIndex i1;
  secondIndex i2;
  thirdIndex i3;
  fourthIndex i4;
  ArrayAd<double, 2> t = (*pf)(wn, nmom, nscatt);
  ArrayAd<double, 3> res(t.rows(), press->number_layer(), t.cols(),
                         t.number_variable());
  res.value() = t.value()(i1, i3);
  if(t.number_variable() > 0)
    res.jacobian() = t.jacobian()(i1, i3, i4);
  return res;
}

void AerosolPropertyHdf::print(std::ostream& Os) const
{
  Os << "AerosolPropertyHdf:\n"
     << "  Hdf file:  " << hdf_file << "\n"
     << "  Hdf group: " << hdf_group << "\n";
}
