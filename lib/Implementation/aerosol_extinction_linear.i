%include "fp_common.i"
%{
#include "aerosol_extinction_linear.h"
%}

%base_import(aerosol_extinction_level)
%import "pressure.i"
%fp_shared_ptr(FullPhysics::AerosolExtinctionLinear)

// SWIG would take this as abstract: model_short_name, which the C++ class
// implements, isn't declared below
%feature("notabstract") FullPhysics::AerosolExtinctionLinear;

namespace FullPhysics {
class AerosolExtinctionLinear : public AerosolExtinctionLevel {
public:
  AerosolExtinctionLinear(const boost::shared_ptr<Pressure>& Press,
			  const blitz::Array<double, 1>& Aext,
			  const std::string& Aerosol_name);

  virtual ~AerosolExtinctionLinear() = default;
    
  %pickle_serialization();
};
}

