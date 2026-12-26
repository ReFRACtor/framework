%include "fp_common.i"
%{
#include "aerosol_extinction_level.h"
%}

%base_import(aerosol_extinction_imp_base)
%base_import(state_mapping)
%base_import(state_mapping_linear)

%import "pressure.i"
%fp_shared_ptr(FullPhysics::AerosolExtinctionLevel)

// SWIG would take this as abstract: model_short_name, which the C++ class
// implements, isn't declared below
%feature("notabstract") FullPhysics::AerosolExtinctionLevel;

namespace FullPhysics {
class AerosolExtinctionLevel : public AerosolExtinctionImpBase {
public:
  AerosolExtinctionLevel(const boost::shared_ptr<Pressure>& Press,
                         const blitz::Array<double, 1>& Aext,
                         const std::string& Aerosol_name,
                         boost::shared_ptr<StateMapping> in_map = boost::make_shared<StateMappingLinear>());
  virtual std::string state_vector_name_i(int i) const;
  %pickle_serialization();
protected:
  virtual void calc_aerosol_extinction() const;
};
}

