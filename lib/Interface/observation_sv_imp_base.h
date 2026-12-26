#ifndef OBSERVATION_SV_IMP_BASE_H
#define OBSERVATION_SV_IMP_BASE_H
#include "observation_sv.h"
#include "sub_state_vector_array.h"

namespace FullPhysics {
/****************************************************************/ /**
  As a design principle, we have each base class with the absolutely
  minimum interface needed for use from the rest of the system. This
  allows us to support any future code that supports this minimum 
  interface.
  
  However, almost always you will want to derive from this class 
  instead. See PressureImpBase for a more complete discussion of this.
*******************************************************************/
class ObservationSvImpBase
  : virtual public SubStateVectorArray2<ObservationSv, Observation> {
public:
  ~ObservationSvImpBase() override = default;
  void update_sub_state_hook() override
  { // Nothing to do
  }

  void print(std::ostream& Os) const override { Os << "ObservationSvImpBase"; }
  ObservationSvImpBase(const ObservationSvImpBase& V) = default;
  ObservationSvImpBase& operator=(const ObservationSvImpBase&) = delete;
protected:
  //-----------------------------------------------------------------------
  /// Default constructor, derived class should call init if they use this
  /// constructor.
  //-----------------------------------------------------------------------

  ObservationSvImpBase() = default;

  //-----------------------------------------------------------------------
  /// Constructor that sets the coefficient() values.
  /// See SubStateVectorArray for a discussion of Mark_according_to_press and
  /// Pdep_start.
  //-----------------------------------------------------------------------
  explicit ObservationSvImpBase(const blitz::Array<double, 1>& Coeff,
                                boost::shared_ptr<StateMapping> in_map =
                                    boost::make_shared<StateMappingLinear>())
  {
    init(Coeff, in_map);
  }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
using SubStateVectorArrayObservationSv =
    SubStateVectorArray2<ObservationSv, Observation>;
}

FP_EXPORT_KEY(ObservationSvImpBase);
FP_EXPORT_KEY(SubStateVectorArrayObservationSv);
#endif
