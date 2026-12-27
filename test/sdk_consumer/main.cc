// Code outside framework that uses the installed library: a framework class
// written and read back, a class of its own derived from a framework class and
// serialized the same way, and a framework exception caught here.
#include "refractor/double_with_unit.h"
#include "refractor/fp_exception.h"
#include "refractor/fp_serialize_support.h"
#include "refractor/pressure_sigma.h"
#include "refractor/serialize_function.h"
#include "refractor/state_mapping.h"
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

namespace FullPhysics {
class ConsumerMapping : public StateMapping {
public:
  explicit ConsumerMapping(double Scale) : scale_(Scale) {}
  ArrayAd<double, 1>
  mapped_state(const ArrayAd<double, 1>& Retrieval_values) const override
  {
    blitz::Array<AutoDerivative<double>, 1> res(Retrieval_values.rows());
    for(int i = 0; i < res.rows(); ++i)
      res(i) = Retrieval_values(i) * scale_;
    return ArrayAd<double, 1>(res);
  }
  ArrayAd<double, 1>
  retrieval_state(const ArrayAd<double, 1>& Initial_values) const override
  {
    return Initial_values;
  }
  std::string name() const override { return "consumer"; }

private:
  double scale_ = 0.0;
  ConsumerMapping() = default;
  FP_SERIALIZABLE();
};

template<class Archive>
void ConsumerMapping::serialize(Archive& ar, const unsigned int)
{
  ar& FP_BASE_OBJECT_NVP(StateMapping) & FP_NVP_(scale);
}
}
FP_EXPORT_KEY(ConsumerMapping);
using namespace FullPhysics;
FP_IMPLEMENT(ConsumerMapping);

namespace {
// Not assert(), which NDEBUG removes
void check(bool Ok, const std::string& What)
{
  std::cout << (Ok ? "ok      " : "FAILED  ") << What << "\n";
  if(!Ok)
    std::exit(1);
}
}

int main()
{
  check(DoubleWithUnit(1.5, "km").convert(Unit("m")).value == 1500.0,
        "unit conversion");

  blitz::Array<double, 1> grid(3);
  grid = 100.0, 500.0, 1000.0;
  auto p = boost::make_shared<PressureSigma>(grid, 1000.0);
  auto p2 = serialize_read_string<Pressure>(serialize_write_string(p));
  check(p2->surface_pressure().value.value() == 1000.0,
        "PressureSigma written and read as Pressure");

  auto m = boost::make_shared<ConsumerMapping>(3.0);
  auto m2 = serialize_read_string<StateMapping>(serialize_write_string(m));
  blitz::Array<double, 1> x(1);
  x = 2.0;
  check(m2->name() == "consumer" &&
            std::abs(m2->mapped_state(ArrayAd<double, 1>(x))(0).value() -
                     6.0) < 1e-12,
        "a class of this program written and read as StateMapping");

  bool caught = false;
  try {
    DoubleWithUnit(1.0, "km").convert(Unit("K"));
  } catch(const Exception& e) {
    caught = !std::string(e.what()).empty();
  }
  check(caught, "a framework exception caught here");
}
