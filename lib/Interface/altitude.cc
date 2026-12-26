#include "altitude.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void Altitude::serialize(Archive& ar,
                         [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(ObservableAltitude);
}

FP_IMPLEMENT(Altitude);
FP_OBSERVER_SERIALIZE(Altitude);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(Altitude)
REGISTER_LUA_END()

typedef std::vector<boost::shared_ptr<Altitude> >::reference 
(std::vector<boost::shared_ptr<Altitude> >::*vt1)(
        std::vector<boost::shared_ptr<Altitude> >::size_type);

// typedef to distinguish between copying value or moving value (C++11) push_back prototoypes 
typedef void(std::vector<boost::shared_ptr<Altitude> >::*pbt1)(
        const std::vector<boost::shared_ptr<Altitude> >::value_type&);

REGISTER_LUA_CLASS_NAME(std::vector<boost::shared_ptr<Altitude> >, VectorAltitude)
.def(luabind::constructor<>())
.def("push_back", ((pbt1) &std::vector<boost::shared_ptr<Altitude> >::push_back))
.def("size", &lua_vector_size<std::vector<boost::shared_ptr<Altitude> > >)
.def("value", ((vt1) &std::vector<boost::shared_ptr<Altitude> >::operator[]))
REGISTER_LUA_END()
// clang-format on
#endif

    //-----------------------------------------------------------------------
    /// Return altitude at the pressure grid.
    //-----------------------------------------------------------------------
    ArrayAdWithUnit<double, 1> Altitude::altitude_grid(
        const Pressure& P, Pressure::PressureGridType Gtype) const
{
  ArrayAdWithUnit<double, 1> pgrid = P.pressure_grid(Gtype);
  blitz::Array<AutoDerivative<double>, 1> res(pgrid.rows());
  Unit u = altitude(pgrid(0)).units;
  for(int i = 0; i < res.rows(); ++i)
    res(i) = altitude(pgrid(i)).convert(u).value;
  return ArrayAdWithUnit<double, 1>(ArrayAd<double, 1>(res), u);
}
