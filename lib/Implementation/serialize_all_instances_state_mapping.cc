// Table entries for the state mappings (lib/StateMapping).
#include "serialize_all_instances.h"
#include "pressure_sigma.h"
#include "state_mapping_at_indexes.h"
#include "state_mapping_basis_matrix.h"
#include "state_mapping_composite.h"
#include "state_mapping_gaussian.h"
#include "state_mapping_interpolate.h"
#include "state_mapping_linear.h"
#include "state_mapping_log.h"
#include "state_mapping_offset.h"
#include "state_mapping_scale.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
boost::shared_ptr<Pressure> press_from()
{
  Array<double, 1> a(5), b(5);
  a = 0;
  b = 0.1, 0.325, 0.55, 0.775, 1.0;
  return boost::make_shared<PressureSigma>(a, b, 1.0);
}

boost::shared_ptr<Pressure> press_to()
{
  Array<double, 1> a(10), b(10);
  a = 0;
  b = 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0;
  return boost::make_shared<PressureSigma>(a, b, 1.0);
}

// Retrieval state used to compare the mapped state of the original and
// the copy, with a Jacobian.
ArrayAd<double, 1> sample_state(int N)
{
  ArrayAd<double, 1> r(N, N);
  for(int i = 0; i < N; ++i) {
    r.value()(i) = 1.0 + 0.5 * i;
    r.jacobian()(i, Range::all()) = 0;
    r.jacobian()(i, i) = 1;
  }
  return r;
}

std::function<void(const StateMapping&, const StateMapping&)>
check_mapping(int N)
{
  return [N](const StateMapping& A, const StateMapping& B) {
    BOOST_CHECK_EQUAL(A.name(), B.name());
    ArrayAd<double, 1> ma = A.mapped_state(sample_state(N));
    ArrayAd<double, 1> mb = B.mapped_state(sample_state(N));
    BOOST_CHECK_MATRIX_CLOSE(ma.value(), mb.value());
    BOOST_CHECK_MATRIX_CLOSE(ma.jacobian(), mb.jacobian());
  };
}

template<class M>
void add_interp(SerializeInstanceTable& T, const std::string& Name)
{
  add_object<M>(
      T, "state_mapping", Name,
      [] { return boost::make_shared<M>(press_to(), press_from()); },
      check_mapping(5))
      .print_name = "StateMapping";
}
}

// None of the state mappings has a print of its own: each prints
// "StateMapping" (StateMapping::print), which is what the print test
// checks for.
void FullPhysics::add_serialize_instances_state_mapping(
    SerializeInstanceTable& T)
{
  add_object<StateMappingLinear>(
      T, "state_mapping", "StateMappingLinear",
      [] { return boost::make_shared<StateMappingLinear>(); },
      check_mapping(3));
  add_object<StateMappingLog>(
      T, "state_mapping", "StateMappingLog",
      [] { return boost::make_shared<StateMappingLog>(); }, check_mapping(3));
  add_object<StateMappingOffset>(
      T, "state_mapping", "StateMappingOffset",
      [] {
        Array<double, 1> o(3);
        o = 1, 2, 3;
        return boost::make_shared<StateMappingOffset>(0.5, o);
      },
      check_mapping(1));
  add_object<StateMappingScale>(
      T, "state_mapping", "StateMappingScale",
      [] {
        Array<double, 1> o(3);
        o = 1, 2, 3;
        return boost::make_shared<StateMappingScale>(1.5, o);
      },
      check_mapping(1));
  add_object<StateMappingAtIndexes>(
      T, "state_mapping", "StateMappingAtIndexes",
      [] {
        Array<int, 1> ind(2);
        ind = 0, 2;
        return boost::make_shared<StateMappingAtIndexes>(ind);
      },
      [](const StateMappingAtIndexes& A, const StateMappingAtIndexes& B) {
        BOOST_CHECK_EQUAL(A.name(), B.name());
        BOOST_CHECK(all(A.retrieval_indexes() == B.retrieval_indexes()));
      });
  add_object<StateMappingBasisMatrix>(
      T, "state_mapping", "StateMappingBasisMatrix",
      [] {
        Array<double, 2> b(3, 2);
        b = 1, 0, 0.5, 0.5, 0, 1;
        return boost::make_shared<StateMappingBasisMatrix>(b);
      },
      check_mapping(2));
  add_object<StateMappingComposite>(
      T, "state_mapping", "StateMappingComposite",
      [] {
        Array<double, 1> o(3);
        o = 1, 2, 3;
        std::vector<boost::shared_ptr<StateMapping>> m;
        m.emplace_back(boost::make_shared<StateMappingLog>());
        m.emplace_back(boost::make_shared<StateMappingScale>(2.0, o));
        return boost::make_shared<StateMappingComposite>(m);
      },
      check_mapping(1));
  add_object<StateMappingGaussian>(
      T, "state_mapping", "StateMappingGaussian",
      [] { return boost::make_shared<StateMappingGaussian>(press_to(), true); },
      check_mapping(3));
  add_interp<StateMappingInterpolateLinearLinear>(
      T, "StateMappingInterpolateLinearLinear");
  add_interp<StateMappingInterpolateLinearLog>(
      T, "StateMappingInterpolateLinearLog");
  add_interp<StateMappingInterpolateLogLinear>(
      T, "StateMappingInterpolateLogLinear");
  add_interp<StateMappingInterpolateLogLog>(T, "StateMappingInterpolateLogLog");
  for(auto& e : T)
    if(e.area == "state_mapping")
      e.print_name = "StateMapping";
}
